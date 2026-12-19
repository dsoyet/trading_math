include("E190.jl")
# Risk pair = worst net liquidation profit, worst scaled slack to peak rule.
# a and q are lots of two contracts. 200 is the scale for both risk rules.
function move192(x,q,a,s,k,b,pct)
    z,y=x
    nz=ny=typemax(Int)
    for d in 0:k
        v,w=z,y
        for g in (2q*s*d,-4max(a-q,0),2a*s*(4-d))
            v+=g
            w=min(w+200g,b*(200+(pct ? v : 0)))
            w<0 && return (v,-1)
        end
        nz=min(nz,v)
        ny=min(ny,w)
    end
    nz,ny
end
start192(z,b,pct)=(z,min(200*(b+z),b*(200+(pct ? z : 0))))
# All objectives on the same six-step probability space.
function distribution192(up=3,down=1)
    [up*3^count_ones(n)+down*3^(6-count_ones(n)) for n in 0:63]
end
function sums192(v)
    out=zeros(Int,128)
    out[64:127]=v
    for j in 63:-1:1
        out[j]=out[2j]+out[2j+1]
    end
    out
end
# Heap prefix index uses the earliest move as most significant bit.
function heap192(v)
    sums192([v[1+Int(bitreverse(UInt64(n))>>58)] for n in 0:63])
end
Base.@kwdef struct Case192
    h::Int=6
    b::Int=40
    pct::Bool=false
    k::Int=1
    d::Int=0
    add::Bool=true
    style::Symbol=:open
    cost::Int=0
    gap::Int=0
    space::Int=0
    first::Symbol=:held
    actual::Vector{Int}=heap192(distribution192())
    belief::Vector{Int}=actual
end
# Subjective optimum, true tie bounds, first winner, stressed hit, violation, prophet mask.
struct Val192
    obj::Int
    low::Int
    high::Int
    win::Int
    stress::Int
    bad::Int
    oracle::UInt64
end
const fail192=Val192(-1,0,0,0,0,0,0)
const nil192=Val192(0,0,0,0,0,0,0)
combine192(l,r)=Val192(l.obj+r.obj,l.low+r.low,l.high+r.high,l.win+r.win,
                      l.stress+r.stress,l.bad+r.bad,l.oracle|r.oracle)
function stop192(c,t,j,x,u)
    target=24+c.cost*max(0,t-3)
    ok=x[1]>=target
    m=c.actual[j]
    a=m*ok
    bits=ok ? (typemax(UInt64)>>(64-(1<<(6-t))))<<((j-(1<<t))<<(6-t)) : UInt64(0)
    Val192(c.belief[j]*ok,a,a,a,m*(u[2]>=0 && u[1]>=target),m*(u[2]<0),bits)
end
function node192(c,t,j,x,u,q,p,last,age)
    t==c.h && return stop192(c,t,j,x,u)
    forced=t==0 && c.first!=:held
    canstop=!forced && (c.style==:open || (c.style==:choose && t==3))
    best=canstop ? stop192(c,t,j,x,u) : fail192
    mask=best.oracle
    limit=forced ? 1 : c.add && age>=c.gap && abs(p-last)>=c.space ? 4 : q
    for a in 1:limit
        y=nil192
        valid=true
        for s in (-1,1)
            v=move192(x,q,a,s,c.k,c.b,c.pct)
            if v[2]<0
                valid=false
                continue
            end
            w=u[2]<0 ? u : move192(u,q,a,s,1,c.b,c.pct)
            child=node192(c,t+1,2j+(s>0),v,w,a,p+4s,a>q ? p : last,a>q ? 1 : age+1)
            valid &= child.obj>=0
            y=combine192(y,child)
        end
        mask |= y.oracle
        valid || continue
        if y.obj>best.obj
            best=y
        elseif y.obj==best.obj
            best=Val192(y.obj,min(best.low,y.low),max(best.high,y.high),best.win,best.stress,best.bad,0)
        end
    end
    Val192(best.obj,best.low,best.high,best.win,best.stress,best.bad,mask)
end
function solve192(c)
    q=Int(c.first!=:new)
    z=q*(-4-2c.d)
    x=start192(z,c.b,c.pct)
    x[2]<0 && return fail192
    node192(c,0,1,x,x,q,-c.d,0,1)
end
prophet192(c,v)=sum(c.actual[64+i]*isodd(v.oracle>>i) for i in 0:63)
function corners192(b,d,pct,k,law)
    ntuple(4) do i
        solve192(Case192(;b,d,pct,k,h=i>2 ? 6 : 3,add=iseven(i),actual=law)).obj
    end
end
# Recover every change without fitting a smooth boundary across discrete switches.
function frontier192(io,d,pct,k)
    law=heap192(distribution192())
    cache=Dict{Int,NTuple{4,Int}}()
    at(b)=get!(() -> corners192(b,d,pct,k,law),cache,b)
    a=max(4+2d,16)
    while a<=80
        left=a
        right=81
        while right-left>1
            m=(left+right)÷2
            if at(m)==at(a)
                left=m
            else
                right=m
            end
        end
        f,g,h,l=at(a)
        println(io,join((d,Int(pct),k,a,left,f,g,h,l,l-g-h+f),","))
        a=right
    end
end
function evidence192()
    a,b,e=ntuple(_->IOBuffer(),3)
    println(a,"D,pct,K,lo,hi,short,shortAdd,long,longAdd,cross")
    println(b,"D,pct,K,update,style,cost,H,add,den,opt,stress,breach,prophet")
    for d in 0:4:12,pct in (false,true),k in 0:1
        frontier192(a,d,pct,k)
        for update in (false,true),style in (:open,:lock,:choose),cost in (0,2),h in (3,6),add in (false,true)
            h==3 && (style==:choose || cost>0) && continue
            update && (d==0 || style!=:open || cost>0) && continue
            law=heap192(distribution192(3,update ? 3^(d÷4) : 1))
            c=Case192(;d,pct,k,style,cost,h,add,actual=law)
            v=solve192(c)
            println(b,join((d,Int(pct),k,Int(update),style,cost,h,Int(add),law[1],v.obj,
                             v.obj<0 ? -1 : v.stress,v.obj<0 ? -1 : v.bad,prophet192(c,v)),","))
        end
    end
    println(e,"pct,K,add,H,history,first,den,low,high,opt,prophet")
    for pct in (false,true),k in 0:1,add in (false,true),h in (4,6),
        history in (:prior,:frozen,:posterior),first in (:new,:carry)
        history==:prior && first==:carry && continue
        actual=heap192(history==:prior ? distribution192() : distribution192(27,1))
        belief=history==:frozen ? heap192(distribution192()) : actual
        # Original lot bought at 0 before UU, adverse delay on the first upward move.
        d=first==:carry ? -8+k : 0
        c=Case192(;pct,k,add,h,actual,belief,first,d)
        v=solve192(c)
        println(e,join((Int(pct),k,Int(add),h,history,first,actual[1],v.low,v.high,v.win,prophet192(c,v)),","))
    end
    map(x->String(take!(x)),(a,b,e))
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,s) in enumerate(evidence192())
        write(joinpath(@__DIR__,"../results/E$(191+i).csv"),s)
    end
end
