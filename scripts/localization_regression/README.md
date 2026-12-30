# 地图定位发版回归

## 本机发版检查

在 Ubuntu 22.04 WSL 的干净定位仓库中执行。工作区的 `src/` 应含定位仓库及 `workspace.repos` 锁定的四个依赖。套件和审核摘要取自仓库外的 `registry/baselines.json`。总脚本加载 ROS 2 Humble，默认新建隔离构建目录。复用同一工作区的缓存时追加 `--build-dir /path/to/build`，会增量构建并核对安装产物、提交和诊断契约。

```bash
export PYTHONNOUSERSITE=1 ROS_LOCALHOST_ONLY=1
tools=scripts/localization_regression
python3 -s "$tools/release_regression.py" --workspace "$WS" --dataset-root "$DATA_ROOT" \
  --suite "$SUITE" --suite-sha256 "$PIN" --out-root "$OUT"
# RUN 为输出的批次目录。SHA 取拟打包的完整提交号。
export RELEASE_MANIFEST="$RUN/release_manifest.json" ARM64_WORKSPACE="$WS"
python3 -s "$tools/release_gate_check.py" --workspace "$WS" --expected-sha "$SHA" --manifest "$RELEASE_MANIFEST"
```

先核对五仓和接口，再跑全部 CTest 和混合建图单测。随后完整校验冻结数据，串行回放必测及诊断用例。`--no-include-diagnostic` 仅省略诊断回放。查看批次内的 `report.md`、`report.html` 和输出根目录的 `history.csv`。实录未通过时保留失败记录并禁止打包。

`arm-release.sh` 的 stage、build、verify 均检查同一批次。build 完成时登记两个压缩包的 SHA-256，verify 先核对两包。可手工追加 `--verify-artifacts <产物目录>` 复查。重新登记不能覆盖不同的摘要。保留校验文件和相对目录下的测试证据。

测试名单变动时，复核原生构建的 `ctest -N --show-only=json-v1` 结果，按名称排序、以换行拼接且不加末尾换行，更新 `release_gate_check.py` 的 `CTEST_PIN`。套件升级需审核后同时更新 `SUITE_PIN` 和本机登记。摘要用于查错，能同时改写校验文件和原始证据的人仍可伪造记录。

## 单独回放与复评

在仓库根目录执行。使用 Python 3.10+、NumPy 和 SciPy。回放另需加载 ROS 2 Humble 与当前工作空间的环境，安装 rosbag2_py 和 MCAP 插件。关闭在线发布和手工初始位姿。原包中的组合导航不参与定位，另存的参考序列只供回放后评分。

```bash
python3 -s -m unittest discover -s scripts/localization_regression -v
cli=scripts/localization_regression/regression.py
# DATA_ROOT 指向本机数据集，SUITE 为冻结清单路径，PIN 取已审核的 SHA-256。
# EXE 和 LIB 分别指向 run_loc_offline 和 liblightning_lm.libs.so。
# OUT 位于仓库以外，首次运行前保证 OUT/candidate 不存在。
common=(--root "$DATA_ROOT" --suite "$SUITE" --suite-sha256 "$PIN")
candidate=(--exe "$EXE" --library "$LIB" --candidate "$OUT/candidate")

# 新回放会先完整校验录包、地图、配置与基线材料。SCRATCH 需能暂存一份裁剪包。
python3 -s "$cli" run "${common[@]}" "${candidate[@]}" --scratch "$SCRATCH" --report "$OUT/result.json"

# 已有同批回放时，每批只做一次完整校验，后续可快速复评。
python3 -s "$cli" verify "${common[@]}" --report "$OUT/source.json"
python3 -s "$cli" compare "${common[@]}" "${candidate[@]}" --report "$OUT/compare.json"
```

- 默认遍历清单中全部必测项，复用冻结基线。用基线二进制另行执行 `run` 可复现已知失败。保留其结果目录，复评时用 `--baseline` 指向它，仍需匹配清单中的基线程序、库和帧摘要。
- `compare` 不重读原始 MCAP 和地图瓦片。各样例子目录需包含 `inputs.sha256`（前五项依次为程序、配置、库、global.pcd、SOLiD 数据库）、`outputs.sha256` 及对应的 `loc.csv`、`frames.csv`。核对程序与库、配置、地图索引、参考、融合帧序列和时间连续性。复用结果发版前须保留同批 `verify` 的成功记录，并核对两份 JSON 的 `suite_sha256` 相同。
- 可重复 `--case` 选择样例。退出码 0 表示当前命令成功，1 表示门槛失败，2 表示输入或执行异常，3 表示只通过了子集。`verify` 不判定发版。发版需要完整的 `run` 或 `compare` 返回 0 且 JSON 中 `release_pass=true`。诊断对照不计入必测通过率。
- 只统计状态为 2、激光定位有效且匹配成功的地图位姿。单独计数有输出但无匹配的帧。初锁要求限时且连续十帧参考偏差不超过 0.5 m。正常工况检查同一融合帧的精度变化和参考覆盖，同时列出速度大于 0.30 m/s 和小于 0.10 m/s 的分组指标，另查停车位移、离群点、连续拒绝、门洞和室内覆盖。非固定解与估计室内段不计绝对精度。返场成功按一次离域返回计一次，首次接受须及时、连续正确，后续不得误锁或再次失锁。初锁合格不保证后续跟踪合格。
- 门槛用于开发回归，具体值和时段由独立数据清单冻结。线上质量标准需单独确认。原始数据、现场坐标、清单、程序和运行产物均在仓库外保存。
