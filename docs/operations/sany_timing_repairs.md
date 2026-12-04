@page timing_contracts 时间一致性检查

# 按边界核对

1. 消息 header 与点内时间：秒与毫秒转换只做一次，扫描末时间与 IMU 覆盖一致。
2. `PredictTo`：状态时间是积分前沿，跨扫描边界截断区间，不对负 dt 取绝对值。
3. 跨线程：sensor 队列保持到达次序，不自动对任意乱序输入按时间排序。
4. PGO：重定位清理旧相对运动队列，防止跨恢复时间段插值。
5. 输出：传感器时间用于位姿关联，steady clock 用于判断真实等待；两种年龄都必须可解释。

**源码依据：** @ref imu_processing.hpp "imu_processing.hpp"、@ref eskf.cc "eskf.cc"、@ref localization.cpp "localization.cpp"、@ref pgo_impl.cc "pgo_impl.cc"、@ref sany_localization_output.cc "sany_localization_output.cc"。
具体积分推导见 @ref imu_deskew "IMU 初始化、时间积分与点云去畸变"；图状态见 @ref pose_graph_theory "位姿图、增量求解与高频平滑"；输出失效门控见 @ref output_contracts "定位状态、车体参考点与 ROS 输出"。

# 回归方法

覆盖重复/回退时间、跨扫描末 IMU、无后续 IMU、长间隔、重定位后旧数据与输出时间单调性。单元测试覆盖局部边界，bag 回放观察各队列丢弃、帧龄和有效输出。WSL 回放通过只能证明该输入和平台条件，不代表域控全栈时延合格。

**定位初始化就绪诊断**

前端完成惯性初始化之后，首帧点云必须满足以下全部条件，才会建立初始局部地图：有限点数至少 500；包含主雷达；点云在第二主方向上不退化。不要求所有雷达都已到达。

不满足时，系统输出 `LIO_SEED_NOT_READY`，字段如下：
- `reason`：取值为 `too_few_points`、`primary_missing` 或 `degenerate_geometry`；
- `finite_points`
- `primary_present`
- `second_variance_m2`
- `waiting_sec`
- `timed_out`

该日志在首次拒绝时输出一次，累计等待满 10 秒时再输出一次。**超时不会强行放行**，系统保持未初始化，直到出现合格帧；合格帧到来后输出 `LIO_FIRST_SCAN`。

需要区分以下几层含义：
- `LIO_FIRST_SCAN` 只表示初始局部地图已建立，**不代表位置正确**，也不代表已输出业务位姿。业务输出仍以重定位确认和系统层输出状态为准。
- 这项保护只防止用极少点或退化的点云建图，**并不能解决车辆在运动中前端发散、或失配后长时间无法恢复的问题**。该问题仍在处理中。
- 如果持续出现 `LIO_SEED_NOT_READY`，应优先检查雷达输入的帧率和单帧点数是否正常。

首帧保护只能防止用退化点云建立初始地图。如果等待时间较长，种子建立后前端的速度和高度仍可能失真；**内部健康状态和地图 GOOD 都不能作为状态已恢复的依据**。

车辆在运动中启动或在失配后的恢复问题仍未解决，相关修复正在验证中。

**驱动恢复边界诊断**

`LIVOX_FRAME_CLOCK_RESET` 表示驱动丢弃了跨时间基准的数据；同一实例内其他正常雷达保持原发布节拍。恢复首帧最多额外丢弃两次，达到上限时输出 `LIVOX_FRAME_RECOVERY_LIMIT` 并退出恢复等待。此时帧完整性不保证，仍需核对输入质量；两个事件都只是诊断上下文，不表示重定位成功或业务输出恢复。
