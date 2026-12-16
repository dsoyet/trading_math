include("E158.jl")
function summary158(csv)
    lines=split(chomp(replace(csv,"\r"=>"")),'\n')
    keys=Tuple(Symbol.(split(first(lines),',')))
    parsecell(s)=isempty(s) ? -1 : occursin("//",s) ? //(parse.(Int,split(s,"//"))...) : parse(Int,s)
    data=[NamedTuple{keys}(Tuple(parsecell.(split(l,',')))) for l in lines[2:end]]
    out=IOBuffer()
    main=filter(x->(x.fee,x.step,x.K)==first(specs158),data)
    rows(j)=filter(x->x.state==j,main)
    cuts(f)=join([count(f(t)) for t in cuts158],"/")
    trip(xs,f)=cuts(t->[f(x,t) for x in xs])
    println(out,"# E158 | 本金与峰值保护的配对图表\n\nP 峰值，B 本金。每状态 256 路，斜线依次为精确、99%、95%。纵向只变状态，横向只变下限。\n")
    println(out,"## 距离完全释放还有多少条路径\n\n每格约 8 路，右侧为精确未达 U 条数。固定本金 5。\n\n~~~")
    for j in (1,13,14,15,16,17),z in (:P,:B)
        xs=rows(j)
        x=first(xs)
        n=count(r->r[z]<r.U,xs)
        println(out,lpad(x.E,2),"/",lpad(x.M,2)," ",z," ",repeat("█",round(Int,n/8))," ",n)
    end
    println(out,"~~~\n\n## 收益与回撤\n\n未达按各自值与共同 U 的门槛比较。越线为 B 达自身门槛必须突破 20% 的条数。末两列是跨路径最大的精确最优最低回撤。\n")
    println(out,"|编号|本金/权益/峰|P 合计|B 合计|P 未达|B 未达|B 越线|P 最大|B 最大|\n|---|---|---|---|---|---|---|---|---|")
    for j in eachindex(states158)
        xs=rows(j)
        miss(z)=trip(xs,(x,t)->100*x[z]<t*x.U)
        breach=trip(xs,(x,t)->x[Symbol("Bdd",t)]>1//5)
        println(out,"|",join((j,join(states158[j],"/"),sum(x.P for x in xs),sum(x.B for x in xs),
            miss(:P),miss(:B),breach,maximum(x.Pdd100 for x in xs),maximum(x.Bdd100 for x in xs)),"|"),"|")
    end
    println(out,"\n## 单端误差损失合计\n\n入、出相对理想单票，括号内为相应误差下两手上限降到一手的额外损失。\n\n|编号|P 入|P 出|B 入|B 出|\n|---|---|---|---|---|")
    for j in eachindex(states158)
        xs=rows(j)
        sums(k)=sum(x[k] for x in xs)
        cell(z,w)=string(sums(Symbol(z,"ideal"))-sums(Symbol(z,w))," (",sums(Symbol(z,w))-sums(Symbol(z,w,"1")),")")
        println(out,"|",j,"|",join([cell(z,w) for z in ("P","B") for w in ("entry","exit")],"|"),"|")
    end
    println(out,"\n## 行为限制\n\n各格为排除全部达标计划的路径数及括号内精确缺口合计。末列是 B 缺口较 P 大、较 P 小的路径数。\n\n|编号|规则|P|B|增 / 减|\n|---|---|---|---|---|")
    for j in (1,13,14,15,16,17),name in rules158
        xs=rows(j)
        gap(x,z)=x[z]-x[Symbol(z,name)]
        cell(z)=string(trip(xs,(x,t)->100*x[Symbol(z,name)]<t*x[z])," (",sum(gap(x,z) for x in xs),")")
        diff=[gap(x,:B)-gap(x,:P) for x in xs]
        println(out,"|",j,"|",name,"|",cell(:P),"|",cell(:B),"|",count(>(0),diff),"/",count(<(0),diff),"|")
    end
    println(out,"\n## 初始状态 1 的控制组\n\n|费/步长/K|P 合计|B 合计|P 禁浮亏加仓排除|B 禁浮亏加仓排除|\n|---|---|---|---|---|")
    for spec in specs158
        xs=filter(x->x.state==1 && (x.fee,x.step,x.K)==spec,data)
        println(out,"|",join(spec,"/"),"|",sum(x.P for x in xs),"|",sum(x.B for x in xs),"|",
            trip(xs,(x,t)->100*x.Pban<t*x.P),"|",trip(xs,(x,t)->100*x.Bban<t*x.B),"|")
    end
    String(take!(out))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../PHASE4_COMPARISON.md"),summary158(read(joinpath(@__DIR__,"../results/E158.csv"),String)))
end
