# 公开研究状态

第二阶段已完成。先读 [研究报告](REPORT_PHASE2.md)，再按 [研究日志](RESEARCH_LOG.md) 核对实验。第一阶段包含 600 条冻结人工行情，E001–E004 见 [实验记录](FINDINGS.md)。

## 从项目根目录验证

~~~powershell
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. experiments/audit_phase2.jl
~~~

单元测试见 [test](test/)。逐文件在独立 Julia 进程运行。基础测试会写示例文件，请在副本中执行。
