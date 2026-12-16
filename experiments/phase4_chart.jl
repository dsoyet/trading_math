function chart()
    dir=joinpath(@__DIR__,"../results")
    rows=split.(readlines(joinpath(dir,"E154.csv"))[2:7],',')
    data=[parse.(Int,split(x,',')) for x in readlines(joinpath(dir,"E156.csv"))[2:end]]
    io=IOBuffer()
    println(io,"# E154 与 E156 | 256 条配对路径\n\n第一组每格约 8 条，第二组每格 1 条。右侧为准确条数。\n\n~~~")
    for (title,idx) in (("回撤降低最优值",9),("禁浮亏加仓降低最优值",10))
        println(io,title)
        for row in rows
            n=parse(Int,row[idx])
            println(io,lpad(row[5],3),"  ",repeat("█",round(Int,n/(idx==9 ? 8 : 1)))," ",n)
        end
    end
    println(io,"~~~\n\n每格约 40 单位。按相同预算汇总单端延迟损失。\n\n~~~")
    for row in rows,t in 4:5
        n=sum(x[3]-x[t] for x in data if x[2]==parse(Int,row[5]))
        println(io,lpad(row[5],3),t==4 ? " 入 " : " 出 ",repeat("█",round(Int,n/40))," ",n)
    end
    println(io,"~~~")
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../PHASE4_CHART.md"),chart())
end
