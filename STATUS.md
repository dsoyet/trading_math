# 公开研究状态

第二阶段已完成。先读 [研究报告](REPORT_PHASE2.md)，再按 [研究日志](RESEARCH_LOG.md) 核对实验。第一阶段包含 600 条冻结人工行情，E001–E004 见 [实验记录](FINDINGS.md)。

## 从项目根目录验证

~~~powershell
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. experiments/audit_phase2.jl
~~~

单元测试见 [test](test/)。逐文件在独立 Julia 进程运行。基础测试会写示例文件，请在副本中执行。

## 第三阶段

[报告与价值摘要](REPORT_PHASE3.md) · [人工证据](results/phase3/) · [完备性评价](COMPLETENESS.md)。仅含人工样本与数学推导。复核请使用 Julia 1.13.5、64 位小端环境和仓库固定依赖。先完成上面的依赖安装，再分进程运行下列命令。

~~~powershell
julia --startup-file=no --project=. experiments/audit_phase3.jl
julia --startup-file=no --project=. test/phase3.jl
julia --startup-file=no --project=. test/frontier.jl
~~~

详细范围与单项检查见 [复现说明](RESEARCH_LOG.md)。不要在原始证据目录内运行生成器。
