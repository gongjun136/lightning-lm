"""按 ROS 2 CDR 布局读取质检所需字段，所有时间统一成整数纳秒。"""
import math
import struct

NS = 1_000_000_000
MS = 1_000_000


class TimeError(ValueError):
    """时间不可用或不满足采集要求。"""


class CDR:
    def __init__(self, data):
        if len(data) < 4 or data[:2] not in (b"\x00\x00", b"\x00\x01"):
            raise ValueError("无效的 CDR 封装头")
        self.endian = "<" if data[1] == 1 else ">"
        self.buf = memoryview(data)[4:]
        self.pos = 0

    def take(self, size):
        start = self.pos
        self.pos += size
        if self.pos > len(self.buf):
            raise ValueError("CDR 消息截断")
        return self.buf[start:self.pos]

    def read(self, kind):
        size = struct.calcsize(self.endian + kind)
        self.pos += -self.pos % size
        return struct.unpack(self.endian + kind, self.take(size))[0]

    def string(self, limit=1024):
        size = self.read("I")
        if not 1 <= size <= limit:
            raise ValueError("CDR 字符串长度无效")
        raw = bytes(self.take(size))
        if raw[-1] != 0 or 0 in raw[:-1]:
            raise ValueError("CDR 字符串终止符无效")
        return raw[:-1].decode("utf-8")

    def header(self, check_time=True):
        sec, nsec = self.read("i"), self.read("I")
        self.string()
        if check_time and (sec <= 0 or nsec >= NS):
            raise TimeError("header.stamp 无效")
        return sec * NS + nsec

    def comm(self):
        source = self.read("H")
        self.read("I")
        stamp = self.read("Q")
        if not source or not 0 < stamp < (1 << 31) * MS:
            raise TimeError("comm_header.source_id 或 stamp_us 无效")
        return stamp * 1000

    def finish(self):
        if not 0 <= len(self.buf) - self.pos <= 3:
            raise ValueError("消息长度与 CDR 布局不一致")


def header_stamp(data):
    return CDR(data).header()


def decode_wheel(data):
    # 对齐 sany_wheel_speed_wire.h。两种布局均能解码时，不能确定字段位置。
    values = []
    for extended in (False, True):
        try:
            cdr = CDR(data)
            if extended:
                cdr.take(16)
            stamp = cdr.header()
            rpm, torque = cdr.read("d"), cdr.read("d")
            if cdr.pos == len(cdr.buf) and abs(rpm) <= 15000 and abs(torque) <= 5000:
                values.append((stamp, rpm, torque, extended))
        except ValueError:
            continue
    if len(values) != 1:
        raise ValueError("SpeThrCAN4 布局不明确或转速、扭矩超限")
    return values[0]


def implement_stamp(data, steering):
    cdr = CDR(data)
    stamp = cdr.comm()
    if steering:
        cdr.header(check_time=False)
        if not 0 <= cdr.read("d") <= 5000:
            raise ValueError("转向传感器电压超出 0–5000 mV")
    elif not all(math.isfinite(cdr.read("d")) for _ in range(3)):
        raise ValueError("机具角度不是有限数值")
    cdr.finish()
    return stamp


def cloud_times(data):
    cdr = CDR(data)
    stamp = cdr.header()
    height, width, count = cdr.read("I"), cdr.read("I"), cdr.read("I")
    if height != 1 or not width or count != 7:
        raise ValueError("点云为空或字段数量与 MID-360 不一致")
    fields = {}
    for _ in range(count):
        name = cdr.string()
        fields[name] = cdr.read("I"), cdr.read("B"), cdr.read("I")
    if fields != {"x": (0, 7, 1), "y": (4, 7, 1), "z": (8, 7, 1), "intensity": (12, 7, 1),
                  "tag": (16, 2, 1), "line": (17, 2, 1), "timestamp": (18, 8, 1)}:
        raise ValueError("点云字段偏移或类型不匹配")
    endian = ">" if cdr.read("B") else "<"
    step, row, length = cdr.read("I"), cdr.read("I"), cdr.read("I")
    if step != 26 or row != width * step or length != row:
        raise ValueError("点云 point_step、row_step 或数据长度不匹配")
    points = cdr.take(length)
    cdr.read("B")
    cdr.finish()
    # 驱动写的是绝对纳秒。按点遍历，允许双精度舍入及包内乱序。
    first = last = None
    for (t,) in struct.iter_unpack(endian + "18xd", points):
        if not stamp - MS <= t <= stamp + 150 * MS:
            raise TimeError("点内 timestamp 与帧时间不一致")
        if last is None or t > last:
            last = t
        if first is None or t < first:
            first = t
    if width > 1 and first == last:
        raise TimeError("点内 timestamp 无推进")
    return stamp, round(last)


def cgi_frame(data, expected):
    cdr = CDR(data)
    stamp = cdr.header()
    if cdr.read("I") != expected or cdr.read("B") or cdr.read("B") != 8:
        raise ValueError(f"CGI 分帧 {expected} 的 ID、帧类型或 DLC 无效")
    payload = cdr.take(8)
    if cdr.read("B") != 1:
        raise ValueError(f"CGI 分帧 {expected} 无效")
    if expected == 800:
        week, millis = struct.unpack_from(">HI", payload)
        if not week or millis >= 604800000:
            raise TimeError("CGI 800 的 GPS 周或周内时间无效")
        # 返回内核接收时间与 GPS 起点以来的纳秒。UTC 秒差由状态或录制配置提供。
        return stamp, (week * 604800000 + millis) * MS
    return stamp, None


def epoch_stamp(data):
    cdr = CDR(data)
    stamp = cdr.header()
    cdr.read("Q")
    if cdr.read("Q") > 8 * MS:
        raise TimeError("CGI 历元接收跨度超过 8 ms")
    return stamp
