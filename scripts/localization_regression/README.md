# 地图定位发版回归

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
