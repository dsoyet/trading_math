module ReplayMasks48
const CHECK3=true
include("E048.jl")
a=rows3("E048.csv")
@assert sort([(t.b,t.m) for t in a])==[(b,m) for b=1:5 for m in (3,5)]
for t in a
    b,m=t.b,t.m
    @assert t.file=="E048-$b-$m.txt"
    saved=hex2bytes(only(readlines(joinpath(phase3,t.file))))
    @assert length(saved)==8192
    for i in eachindex(saved)
        x=rand(Xoshiro(2610000+i),-10000:10000,9)[1:b+m-1]
        @assert last(kernel48(x,b,m))==saved[i]
    end
end
end
module Replay50
const CHECK3=true
println("Replaying E050")
include("E050.jl")
end
module Replay51
const CHECK3=true
println("Replaying E051")
include("E051.jl")
end
module Replay54
const CHECK3=true
println("Replaying E054")
include("E054.jl")
write3("E054.csv",rows54())
end
module Replay56
const CHECK3=true
println("Replaying E056")
include("E056.jl")
end
module Replay57
const CHECK3=true
println("Replaying E057")
include("E057.jl")
end
module Replay60
const CHECK3=true
println("Replaying E060")
include("E060.jl")
end
module Replay63
const CHECK3=true
println("Replaying E063")
include("E063.jl")
end
module Replay68
const CHECK3=true
println("Replaying E068")
include("E068.jl")
end
module Replay73
const CHECK3=true
println("Replaying E073")
include("E073.jl")
run73()
end
module ReplaySearch81
const CHECK3=true
include("E081.jl")
function reproduce81()
    rows=NamedTuple[]
    for i=1:171131
        z=search81(d051(i))
        if !isnothing(z)
            push!(rows,(;i,z...))
            break
        end
        i%10000==0 && push!(rows,(;i,L=0,D=0,lo=0,hi=0,V=0))
    end
    write3("E081-search.csv",rows)
end
reproduce81()
end
module ReplaySamples85
const CHECK3=true
include("E085.jl")
for block=1:16
    write3("E085-$block.csv",reduce(vcat,[sample85(i) for i=512block-511:512block]))
end
end
module CheckReport3
include("phase3.jl")
include("read3.jl")
function check_report()
    report=read(joinpath(@__DIR__,"..","REPORT_PHASE3.md"),String)
    @assert length(collect(eachmatch(r"(?m)^## [0-9]+　",report)))==13
    for m in eachmatch(r"\]\(([^)]+\.md)\)",report)
        @assert isfile(joinpath(@__DIR__,"..",m[1]))
    end
    for ((kind,pct),g) in groups3(t->(t.kind,t.pct),rows3("E080-summary.csv"))
        label=(kind=="joint" ? "B" : "C")*(pct==1 ? " 比例" : " 金额")
        a=[sum(t->getproperty(t,k),g) for k in (:base,:all4,:flat,:zero,:multi)]
        under=count(t->t.residual>0,g)
        over=count(t->t.residual<0,g)
        row="|$label|"*join(a,"|")*"|$(under)／$over|"
        println(row)
        @assert occursin(row,report)
        kind=="independent" && pct==1 && @assert sum(t.hidden for t in g)==5
    end
    hs=filter(t->t.kind=="independent" && t.capped>0,rows3("E083-summary.csv"))
    @assert (length(hs),count(t->t.dd1>t.dd0,hs),count(t->t.dd1<t.dd0,hs))==(514,80,169)
    tags=filter(t->t.h==95 && t.risk==1,rows3("E079.csv"))
    @assert (length(tags),count(t->t.mask>0,tags),sum(t.plan for t in tags))==(97,18,36)
    p=filter(t->t.kind=="joint" && t.batch==2,rows3("E059.csv"))
    pairs=[(only(t for t in g if t.side==1),only(t for t in g if t.side==-1)) for (_,g) in groups3(t->(t.i,t.batch),p)]
    @assert length(pairs)==96 && count(t->t[1].v>t[2].v,pairs)==94 && count(t->t[1].pos>t[2].pos,pairs)==95
    @assert [count(t->sign(t[1].h99-t[2].h99)==z,pairs) for z in (1,-1,0)]==[36,26,34]
    states=groups3(t->(t.k,t.h,t.r),rows3("E127.csv"))
    @assert length(states)==14 && count(x->any(z->z.hi<0,last(x)),states)==4
    a=only(t for t in rows3("E149.csv") if t.n==65536 && t.k==2 && t.B==12)
    b=only(t for t in rows3("E151.csv") if t.n==65536 && t.B==12)
    @assert round.([a.lo,a.hi,a.fixed,a.fixed+a.n]./(1<<56);digits=5)==[.71274,.71274,.60000,.60000]
    @assert round.([b.lo,b.hi]./(1<<50);digits=5)==[.71812,.71812]
    println("report values and links matched")
end
check_report()
end
