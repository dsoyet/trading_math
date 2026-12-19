include("../src/data.jl")
using Printf
const U201=100000
const fee201=U201÷10
struct Ticket201
    id::Int
    at::Int
    lag::Int
    bars::Vector{Float64} # anchor-15 through anchor+38
    clock::Vector{Float64} # anchor-16 through anchor+38
end
function tickets201(id,r,n,pad,times=collect(0.0:length(r)))
    @assert pad>=52 && length(r)==n+2pad && length(times)==length(r)+1
    out=Ticket201[]
    for t in 16:56:n-38
        i=t+pad
        sigma=sqrt(sum(abs2,@view r[i-67:i-4])/64)
        seg=@view r[i-3:i]
        sigma>0 && sum(seg)<=-1.5sigma && count(<(0),seg)>=2 || continue
        p=lo=0.0
        lag=-1
        for j in 1:6
            p+=r[i+j]
            lo=min(lo,p)
            if p-lo>=2sigma
                lag=j
                break
            end
        end
        push!(out,Ticket201(id,t,lag,r[i-15:i+38]./sigma,times[i-15:i+39]))
    end
    out
end
ticks201(o,raw)=round.(Int,U201.*(raw ? o.bars : clamp.(o.bars,-2,2)))
struct Plan201
    e::Int
    x::Int
    q::Int
    add::Int
end
function plan201(o,side,clock,rule=:one)
    e=side==:L ? 0 : o.lag
    e<0 && return Plan201(0,0,0,0)
    x=clock==:equal ? e+16 : clock==:short ? e+10 : 16
    first=sum(@view o.bars[17+e:21+e])
    add=(rule==:up && first>0) || (rule==:down && first<0)
    Plan201(e,x,rule==:two ? 2 : 1,Int(add))
end
# Both endpoints move together only in joint mode. At touching events preserve order.
function trade201(r,p,i,j,joint)
    p.q==0 && return (0,0)
    e=p.e+i
    x=p.x+j
    mid=p.e+5+(joint ? i : 0)
    @assert -16<=e<=x<=38 && (p.add==0 || e<=mid<=x)
    z=-fee201*p.q
    peak=0
    dd=-z
    q=p.q
    for t in e:x
        if p.add==1 && t==mid
            q+=1
            z-=fee201
            dd=max(dd,peak-z)
        end
        t==x && break
        z+=q*r[t+17]
        peak=max(peak,z)
        dd=max(dd,peak-z)
    end
    z-=q*fee201
    z,max(dd,peak-z)
end
function shifts201(mode,k)
    mode==:joint && return [(i,i) for i in -k:k]
    mode==:entry && return [(i,0) for i in -k:k]
    mode==:exit && return [(0,i) for i in -k:k]
    mode==:late && return [(i,i) for i in 0:k]
    mode==:lead && return [(i,i) for i in -k:0]
    @assert mode==:ind
    [(i,j) for i in -k:k for j in -k:k]
end
const modes201=(:joint,:late,:lead,:entry,:exit,:ind)
maxk201(m)=m in (:entry,:exit,:ind) ? 5 : 16
fmt201(x::AbstractFloat)=isfinite(x) ? (@sprintf("%.9f",x)) : "NA"
fmt201(x)=string(x)
row201(io,x...)=println(io,join(fmt201.(x),","))
# Total over tickets of each scenario, and individual minima across scenarios.
function stats201(os,plans,rs,shifts,mode)
    n=length(os)
    m=length(shifts)
    wealth=zeros(Int,m)
    win=loss=hit=profit=damage=pathmin=solid=target=ddmax=breach=entered=0
    minall=typemax(Int)
    duration=full=0.0
    for l in eachindex(os)
        p=plans[l]
        o=os[l]
        full+=o.clock[39]-o.clock[17] # 22 bars
        if p.q==0
            minall=min(0,minall)
            continue
        end
        entered+=1
        low=typemax(Int)
        for (s,(i,j)) in enumerate(shifts)
            z,dd=trade201(rs[l],p,i,j,mode in (:joint,:late,:lead))
            wealth[s]+=z
            low=min(z,low)
            win+=z>0
            loss+=z<0
            hit+=z>=2U201
            profit+=max(0,z)
            damage+=max(0,-z)
            breach+=dd>110U201
            ddmax=max(ddmax,dd)
            duration+=o.clock[17+p.x+j]-o.clock[17]
        end
        pathmin+=low
        minall=min(minall,low)
        solid+=low>0
        target+=low>=2U201
    end
    # Budget clock is the original (unshifted) reserved span, including waiting.
    cal=sum(os[i].clock[17+plans[i].x]-os[i].clock[17] for i in eachindex(os) if plans[i].q>0;init=0.0)
    pnl=sum(wealth)/U201
    ratio=loss*float(profit)/(win*float(damage))
    gross=pnl/(m*entered)+0.2
    need=gross>0.2 ? (1+0.2/gross)/2 : NaN
    (n,entered,m,win/(m*entered),hit/(m*entered),pnl/(m*entered),
     win/(m*n),hit/(m*n),pnl/(m*n),ratio,minimum(wealth)/(U201*entered),
     minimum(wealth)/(U201*n),pathmin/(U201*entered),pathmin/(U201*n),
     minall/U201,ddmax/U201,breach/(m*entered),solid/entered,solid/n,target/entered,target/n,
     pnl/(m*cal),pnl/(m*full),pnl/duration,need,breach/(m*n),minimum(wealth)/(U201*n*22))
end
function main201(io,signio,name,os; raw=false,paired=false)
    rows=paired ? filter(o->o.lag>=0,os) : os
    rs=[ticks201(o,raw) for o in rows]
    for side in (paired ? (:L,) : (:L,:R)), clock in (side==:L ? (:equal,) : (:equal,:deadline))
        plans=[plan201(o,side,clock) for o in rows]
        tag=paired ? :matchedL : side
        for mode in modes201
            for k in 0:maxk201(mode)
                vals=stats201(rows,plans,rs,shifts201(mode,k),mode)
                row201(io,name,Int(raw),tag,clock,mode,k,vals...)
            end
        end
        if !raw
            for d in -16:16
                v=stats201(rows,plans,rs,[(d,d)],:joint)
                row201(signio,name,tag,clock,d,v[1:9]...,v[16])
            end
        end
    end
end
function menu203(io,name,os)
    rs=[ticks201(o,false) for o in os]
    for side in (:L,:R),mode in (:joint,:entry,:exit,:ind),k in (0,1,3,5)
        sh=shifts201(mode,k)
        n=length(os)
        labels=collect(Iterators.product((:one,:two,:up,:down),(:short,:equal)))[:]
        minima=zeros(Int,n,8)
        total=zeros(Int,length(sh),8)
        for (i,o) in enumerate(os),(l,(rule,clock)) in enumerate(labels)
            p=plan201(o,side,clock,rule)
            low=typemax(Int)
            for (s,(a,b)) in enumerate(sh)
                z,dd=trade201(rs[i],p,a,b,mode==:joint)
                @assert dd<=110U201
                low=min(z,low)
                total[s,l]+=z
            end
            minima[i,l]=low
        end
        oracle=max.(0,vec(maximum(minima,dims=2)))
        best=sum(oracle)
        for (rule,subset) in ((:all,1:8),(:short,1:4),(:noAdd,[1,2,5,6]),(:one,[1,5]),(:frozen,[5]))
            v=rule==:frozen ? minima[:,5] : max.(0,vec(maximum(minima[:,subset],dims=2)))
            fixed=vec(minimum(total[:,subset],dims=1))
            reselect=rule==:frozen ? only(fixed) : max(0,maximum(fixed))
            value=sum(v)
            upper=sum(max(0,maximum(x)) for x in eachrow(minima[:,subset]))
            samefloor=maximum(sum(minima[:,j]) for j in subset)
            robustfixed=rule==:frozen ? samefloor : max(0,samefloor)
            @assert robustfixed<=value<=best && robustfixed<=reselect
            @assert rule==:frozen || upper==value
            row201(io,name,side,mode,k,rule,n,reselect/(n*U201),value/(n*U201),
                   count(>=(2U201),v)/n,count(i->20v[i]<19oracle[i],eachindex(v)),
                   Int(20value>=19best),robustfixed/(n*U201))
        end
    end
end
function byseries204(io,name,os)
    for id in sort(unique(o.id for o in os))
        rows=filter(o->o.id==id,os)
        rs=[ticks201(o,false) for o in rows]
        for side in (:L,:R),k in (0,1,5,16)
            plans=[plan201(o,side,:equal) for o in rows]
            v=stats201(rows,plans,rs,shifts201(:joint,k),:joint)
            row201(io,name,id,side,k,v[1:9]...)
        end
    end
end
function buffers201()
    a,b,c,d=ntuple(_->IOBuffer(),4)
    println(a,"group,raw,side,clock,mode,K,N,entered,scenes,winIn,hitIn,meanIn,winAll,hitAll,meanAll,payoff,worstSharedIn,worstSharedAll,avgWorstIn,avgWorstAll,minSingle,maxDD,breachIn,solidIn,solidAll,secureIn,secureAll,rateIn,rateAll,shiftRateIn,needDirection,breachAll,worstPer22Bars")
    println(b,"group,side,clock,offset,N,entered,scenes,winIn,hitIn,meanIn,winAll,hitAll,meanAll,maxDD")
    println(c,"group,side,mode,K,menu,N,bestCommon,oracle,secureAll,fail95,in95,fixedFloor")
    println(d,"group,id,side,K,N,entered,scenes,winIn,hitIn,meanIn,winAll,hitAll,meanAll")
    a,b,c,d
end
function group201(buf,name,os;extra=true)
    a,b,c,d=buf
    main201(a,b,name,os)
    main201(a,b,name,os;paired=true)
    main201(a,b,name,os;raw=true)
    extra && menu203(c,name,os)
    byseries204(d,name,os)
end
function synthetic201()
    buf=buffers201()
    for family in 1:6
        rows=Ticket201[]
        for id in 1:100
            r=sample(@sprintf("D%03d-%03d",family,id))
            append!(rows,tickets201(id,r,10000,1000))
        end
        group201(buf,"F$family",rows)
        if family!=1
            for part in 1:5
                sub=filter(o->(o.id-1)÷20+1==part,rows)
                group201(buf,"F$(family)p$part",sub;extra=false)
            end
        end
    end
    map(x->String(take!(x)),buf)
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,s) in enumerate(synthetic201())
        write(joinpath(out,"E$(200+i).csv"),s)
    end
end
