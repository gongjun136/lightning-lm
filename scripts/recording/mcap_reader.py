"""顺序读 ROS 2 MCAP。按记录或 chunk 分配，不依赖索引或 Python MCAP 包。"""
import ctypes
from functools import lru_cache
import io
import struct
import zlib

MAGIC = b"\x89MCAP0\r\n"
MAX_RECORD = 256 << 20
HEADER, FOOTER, SCHEMA, CHANNEL, MESSAGE, CHUNK = range(1, 7)
STATISTICS, DATA_END = 11, 15


def unpack(fmt, data, offset=0):
    try:
        return struct.unpack_from("<" + fmt, data, offset)
    except struct.error as exc:
        raise ValueError("MCAP 记录不完整") from exc


def string(data, offset):
    size, = unpack("I", data, offset)
    end = offset + 4 + size
    if end > len(data):
        raise ValueError("MCAP 字符串截断")
    return data[offset + 4:end].decode("utf-8"), end


def quick_file(path):
    """仅读文件两端及摘要记录头。无索引时保留 metadata 的计数和时间供快检。"""
    size = path.stat().st_size
    with path.open("rb") as stream:
        if size < 8 + 9 + 13 + 37 or stream.read(8) != MAGIC or stream.read(1) != b"\x01":
            raise ValueError(f"{path.name} 缺少 MCAP 文件头")
        head_size, = unpack("Q", stream.read(8))
        if head_size < 8 or 17 + head_size > size - 50:
            raise ValueError(f"{path.name} 的 MCAP 文件头长度无效")
        stream.seek(-37, 2)
        op, length, summary, offsets, _ = unpack("BQQQI", stream.read(29))
        if op != FOOTER or length != 20 or stream.read(8) != MAGIC:
            raise ValueError(f"{path.name} 缺少 MCAP footer 或尾部魔数")
        end = size - 37
        start = summary or end
        if not 17 + head_size + 13 <= start <= end or (offsets and not start <= offsets < end):
            raise ValueError(f"{path.name} 的摘要位置异常")
        stream.seek(start - 13)
        if unpack("BQ", stream.read(9)) != (DATA_END, 4):
            raise ValueError(f"{path.name} 缺少 DataEnd")
        stream.seek(start)
        result = {"bytes": size, "statistics": False}
        while stream.tell() < end:
            kind, amount = unpack("BQ", stream.read(9))
            boundary = stream.tell() + amount
            if boundary > end:
                raise ValueError(f"{path.name} 的摘要截断")
            if kind == STATISTICS:
                if amount < 46:
                    raise ValueError("MCAP 统计记录长度无效")
                count, first, last = unpack("Q18xQQ", stream.read(42))
                result.update(statistics=True, count=count, first_ns=first, last_ns=last)
            stream.seek(boundary)
        return result


@lru_cache(maxsize=1)
def zstd():
    lib = ctypes.CDLL("libzstd.so.1")
    lib.ZSTD_decompress.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_size_t]
    lib.ZSTD_decompress.restype = ctypes.c_size_t
    return lib


def chunk(data):
    first, last, size, crc = unpack("QQQI", data)
    encoding, pos = string(data, 28)
    compressed, = unpack("Q", data, pos)
    if size > MAX_RECORD or compressed != len(data) - pos - 8:
        raise ValueError("MCAP chunk 长度异常或超过 256 MiB")
    raw = data[pos + 8:]
    if encoding == "zstd":
        target = ctypes.create_string_buffer(size)
        if zstd().ZSTD_decompress(target, size, raw, len(raw)) != size:
            raise ValueError("MCAP zstd 解压失败")
        raw = target.raw
    elif encoding:
        raise ValueError(f"不支持的 MCAP 压缩格式 {encoding}")
    if len(raw) != size or (crc and zlib.crc32(raw) != crc):
        raise ValueError("MCAP chunk 长度或 CRC 校验失败")
    return first, last, raw


def records(stream, active=False):
    while True:
        head = stream.read(9)
        if not head or (active and len(head) < 9):
            return
        kind, size = unpack("BQ", head)
        if size > MAX_RECORD:
            raise ValueError("单条 MCAP 记录超过 256 MiB")
        data = stream.read(size)
        if len(data) != size:
            if active:
                return
            raise ValueError("MCAP 记录未写完整")
        yield head, kind, data


def messages(path, active=False):
    """按磁盘顺序返回话题、类型、记录时间和 CDR。录中探测只读到最后一条完整记录。"""
    schemas, channels = {}, {}

    def event(kind, data):
        if kind == SCHEMA:
            key, = unpack("H", data)
            name, _ = string(data, 2)
            if not key or schemas.setdefault(key, name) != name:
                raise ValueError("MCAP 消息定义 ID 无效或冲突")
        elif kind == CHANNEL:
            key, schema = unpack("HH", data)
            topic, pos = string(data, 4)
            encoding, _ = string(data, pos)
            if encoding != "cdr" or (schema and schema not in schemas):
                raise ValueError(f"{topic} 缺少消息定义或编码不是 CDR")
            pair = topic, schemas.get(schema)
            if channels.setdefault(key, pair) != pair:
                raise ValueError(f"{topic} 的 MCAP 通道 ID 冲突")
        elif kind == MESSAGE:
            key, _, stamp, _ = unpack("HIQQ", data)
            if key not in channels or not stamp:
                raise ValueError("MCAP 消息通道或记录时间无效")
            topic, name = channels[key]
            return topic, name, stamp, data[22:]
        else:
            raise ValueError(f"MCAP chunk 内有非法记录 {kind}")

    with path.open("rb") as stream:
        magic = stream.read(8)
        if active and len(magic) < 8:
            return
        if magic != MAGIC:
            raise ValueError("MCAP 魔数不匹配")
        data_crc, summary_crc = zlib.crc32(magic), 0
        ended = started = False
        for head, kind, data in records(stream, active):
            if not started:
                if kind != HEADER:
                    raise ValueError("MCAP 缺少 Header")
                started = True
            elif kind == HEADER:
                raise ValueError("MCAP 重复 Header")
            if kind == FOOTER:
                _, _, crc = unpack("QQI", data)
                if not ended or len(data) != 20 or (not active and stream.read(9) != MAGIC):
                    raise ValueError("MCAP 末尾结构异常")
                if crc and zlib.crc32(head + data[:16], summary_crc) != crc:
                    raise ValueError("MCAP 摘要 CRC 校验失败")
                return
            if kind == DATA_END:
                crc, = unpack("I", data)
                if ended or len(data) != 4 or (crc and crc != data_crc):
                    raise ValueError("MCAP DataEnd 或数据 CRC 校验失败")
                ended = True
                continue
            if ended:
                if kind in (MESSAGE, CHUNK):
                    raise ValueError("MCAP 摘要区含消息")
                summary_crc = zlib.crc32(data, zlib.crc32(head, summary_crc))
                continue
            data_crc = zlib.crc32(data, zlib.crc32(head, data_crc))
            if kind == CHUNK:
                first, last, raw = chunk(data)
                low, high = 1 << 64, 0
                for _, inner, payload in records(io.BytesIO(raw)):
                    item = event(inner, payload)
                    if item:
                        low, high = min(low, item[2]), max(high, item[2])
                        yield item
                if high and (low, high) != (first, last):
                    raise ValueError("MCAP chunk 的首尾时间与消息不符")
            elif kind in (SCHEMA, CHANNEL, MESSAGE):
                item = event(kind, data)
                if item:
                    yield item
        if not active:
            raise ValueError("MCAP 缺少 footer")
