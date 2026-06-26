# Mini Multi-Agent Coordination（迷你多智能体协同）

**从零开始、零依赖的 C 语言实现**，涵盖多智能体协同控制理论，包括共识协议、分布式优化、集体智能、集群/群集运动、编队控制、覆盖控制、图论协同和任务分配。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教科书中的公式转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-collective-intelligence](mini-collective-intelligence/) | 群体智能、蚁群优化、间接通信（Stigmergy）、群体智慧、信息级联、涌现度量 | MIT 6.883, Stanford CS223A, Berkeley CS287 |
| [mini-consensus-protocol](mini-consensus-protocol/) | 连续/离散共识、平均/最大/最小/加权共识、图拉普拉斯矩阵、代数连通度、Perron 矩阵、收敛性分析 | MIT 6.241J, Caltech CMS/EE 144, UCSB ECE 271A |
| [mini-coverage-control](mini-coverage-control/) | Voronoi 划分、Lloyd 算法、质心 Voronoi、定位优化、密度覆盖、多智能体感知网络 | MIT 2.12, UCSD MAE 247, UPenn MEAM 620 |
| [mini-distributed-optimization](mini-distributed-optimization/) | DGD、次梯度法、ADMM、原始-对偶法、EXTRA、Push-Sum、分布式共识优化、近端算子 | Stanford EE364B, MIT 6.253, CMU 10-725 |
| [mini-flocking-swarming](mini-flocking-swarming/) | Reynolds 鸟群模型（分离/对齐/聚合）、Vicsek 模型（相变）、Cucker-Smale（涌现对齐）、序参量分析 | Princeton COS 522, ETH 263-4650, Cambridge Part III |
| [mini-formation-control](mini-formation-control/) | 梯度编队、距离编队、图刚性理论、共识编队、编队稳定性 | MIT 6.241J, KTH FEL4000, UCSB ECE 594 |
| [mini-graph-based-multi-agent](mini-graph-based-multi-agent/) | 谱图方法、集结（Rendezvous）、包容控制、基于图的集群/覆盖/跟踪、协同搬运 | Georgia Tech AE 6531, Princeton MAE 345 |
| [mini-task-allocation](mini-task-allocation/) | 市场分配、拍卖算法、匈牙利法、共识分配、联盟形成、多机器人任务分配（MRTA） | CMU 15-887, USC CSCI 545, MIT 16.410 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块直接映射到经典论文和研究生课程内容
- **实用演示程序** — 相变图、序参量跟踪、共识收敛曲线、覆盖优化、任务分配基准测试

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-collective-intelligence
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-multi-agent-coordination/
├── mini-collective-intelligence/   # 群体智能、间接通信、群体智慧
├── mini-consensus-protocol/        # 分布式共识、拉普拉斯矩阵、收敛性
├── mini-coverage-control/          # Voronoi 划分、Lloyd 算法、定位优化
├── mini-distributed-optimization/  # ADMM、DGD、EXTRA、Push-Sum、近端方法
├── mini-flocking-swarming/         # Reynolds、Vicsek、Cucker-Smale、序参量
├── mini-formation-control/         # 梯度/距离编队、图刚性
├── mini-graph-based-multi-agent/   # 集结、包容、谱协同
└── mini-task-allocation/           # 拍卖、匈牙利法、共识分配、联盟形成
```

## 许可证

MIT
