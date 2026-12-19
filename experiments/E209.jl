include("../src/capability.jl")
using .TradingCapability
include("E201.jl")
line209(io,a...)=println(io,join(a,","))
fmt209(v)=ismissing(v) ? "NA" : @sprintf("%.9f",v)
rat209(a,b)=b>0 ? fmt209(a/b) : "NA"
shock209(k,v;kw...)=Shock(k,[v=>1];kw...)

function segments209(x,q)
    trades=Tuple{Int,Float64}[]
    t=1
    while t<=length(q)
        j=t
        while j<length(q) && sign(q[j+1])==sign(q[t])
            j+=1
        end
        q[t]!=0 && push!(trades,(j-t+1,sum(q[t:j].*x[t:j])))
        t=j+1
    end
    trades
end

function curve209()
    io=IOBuffer()
    line209(io,"K,offset,flip,n,longFrac,net,longNetShare,longGrossShare,win,payoff,winLen,lossLen,top20Gross")
    for k in (1,5,20), d in (-2k,-k,0,k,2k)
        trades=Tuple{Int,Float64}[]
        for i in 1:8
            x=window(sample(@sprintf("D001-%03d",i)),10000,2k)
            q=[sign(sum(@view x[t-k:t+k])) for t in 2k+1:10000+2k]
            plan=Plan(i,[zeros(2k);q;zeros(2k)])
            r=only(simulate(x,Rules(fee=0.),plan,[shock209(:shift,d)]).rows)
            ts=segments209(x,r.q)
            @assert isapprox(sum(last,ts),r.profit,atol=1e-7)
            append!(trades,ts)
        end
        n=length(trades)
        for p in (0.,.25,.5)
            net=gross=longnet=longgross=wins=wl=ll=loss=0.
            head=Tuple{Float64,Float64}[]
            for (l,g) in trades, (s,w) in ((1,1-p),(-1,p))
                z=s*g
                net+=w*z
                l>k && (longnet+=w*z)
                if z>0
                    wins+=w
                    wl+=w*l
                    gross+=w*z
                    l>k && (longgross+=w*z)
                    push!(head,(z,w))
                elseif z<0
                    ll+=w*l
                    loss-=w*z
                end
            end
            left=wins/5
            top=0.
            for (z,w) in sort!(head,rev=true)
                top+=min(left,w)*z
                left-=min(left,w)
                left<=0 && break
            end
            line209(io,k,d,p,n,fmt209(count(t->t[1]>k,trades)/n),fmt209(net),
                    rat209(longnet,net),rat209(longgross,gross),fmt209(wins/n),
                    rat209(gross*(n-wins),loss*wins),rat209(wl,wins),rat209(ll,n-wins),rat209(top,gross))
        end
    end
    String(take!(io))
end

const branches210=([40,-32,60,8,8],[40,4,24,8,8])
const h210=Rules(capital=200,fee=1,cap=8,dd=.2)
fast210(q)=q[1]>q[2]<q[3]
plans210()=[Plan(join(q),collect(q)) for q in vec(collect(Iterators.product(ntuple(_->0:2:8,5)...)))]
function assess210(p,ops)
    paths=[simulate(x,h210,p,ops).rows for x in branches210]
    reject=maximum(sum(r.weight for r in rows if !isempty(r.errors);init=0.) for rows in paths)
    risk=maximum(sum(r.weight for r in rows if isempty(r.errors) && r.risk;init=0.) for rows in paths)
    v=reject>0 ? missing : minimum(sum(r.weight*r.profit for r in rows) for rows in paths)
    (;reject,risk,v,ok=reject==risk==0)
end

function menu210()
    modes=Pair{String,Vector{Shock}}["base"=>Shock[]]
    for k in (:add,:reduce)
        push!(modes,"late_$k"=>[shock209(k,1)])
    end
    for l in 0:2
        push!(modes,"limit$l"=>[shock209(:limit,l)])
    end
    for p in (.1,.25,.5,.75,1.)
        law=p==1 ? [true=>1.] : [false=>1-p,true=>p]
        for k in (:add,:reduce)
            push!(modes,"skip_$(k)_$p"=>[Shock(:omit,law;scope=e->e.kind==k)])
        end
        push!(modes,"iid_$p"=>[Shock(:omit,law)],"shared_$p"=>[Shock(:omit,law;group=e->0)])
    end
    modes
end

function curve210()
    io=IOBuffer()
    line209(io,"mode,valid,V,noFast,cost,witness,cut,frozenN,rejectedPlans,riskyPlans,maxReject,maxRisk,stillValid,stillAtCut,frozenMin,frozenMax")
    pool=plans210()
    base=[assess210(p,()) for p in pool]
    v0=maximum(r.v for r in base if r.ok)
    @assert v0==620
    for (mode,ops) in menu210()
        rs=isempty(ops) ? base : [assess210(p,ops) for p in pool]
        valid=findall(r->r.ok,rs)
        v,i=findmax(i->rs[i].v,valid)
        b=maximum(rs[j].v for j in valid if !fast210(pool[j].q))
        for cut in (100,99,95)
            frozen=rs[findall(r->r.ok && 100r.v>=cut*v0,base)]
            ok=filter(r->r.ok,frozen)
            line209(io,mode,length(valid),fmt209(v),fmt209(b),fmt209(v-b),pool[valid[i]].id,cut,length(frozen),
                count(r->r.reject>0,frozen),count(r->r.risk>0,frozen),fmt209(maximum(r->r.reject,frozen)),
                fmt209(maximum(r->r.risk,frozen)),length(ok),count(r->100r.v+1e-7>=cut*v0,ok),
                isempty(ok) ? "NA" : fmt209(minimum(r->r.v,ok)),isempty(ok) ? "NA" : fmt209(maximum(r->r.v,ok)))
        end
    end
    String(take!(io))
end

function specs211()
    rows=[("base",:one,:equal,Shock[])]
    for k in (1,3,5), op in (:shift,:entry,:exit)
        push!(rows,("$(op)$k",:one,:equal,[shock209(op,k)]))
    end
    push!(rows,("lead5",:one,:equal,[shock209(:shift,-5)]))
    for d in (0,5)
        ops=[shock209(:shift,d)]
        push!(rows,("short$d",:one,:short,ops),("two$d",:two,:equal,ops))
        for k in (:up,:down)
            push!(rows,("$k$d",k,:equal,ops),
                 ("$(k)late$d",k,:equal,[ops;shock209(:add,3)]),
                 ("$(k)miss$d",k,:equal,[ops;Shock(:omit,[false=>3,true=>1])]))
        end
    end
    rows
end
function tickets209(i,r,n,h)
    os=tickets201(i,r,n,h)
    first(os,min(4,length(os)))
end
function table211(groups)
    io=IOBuffer()
    line209(io,"group,side,mode,n,entered,adds,early,mean,win,fee,breakEvenCorrect,worstTicket,meanCashDD")
    h=Rules(capital=1e8,fee=fee201,cap=2)
    for (g,os) in groups, side in (:L,:R), (mode,rule,clock,ops) in specs211()
        n=length(os)
        entered=adds=0
        net=win=fees=early=dd=0.
        worst=Inf
        for o in os
            p=plan201(o,side,clock,rule)
            q=[p.e<=t<p.x ? p.q+p.add*(t>=p.e+5) : 0 for t=-16:37]
            entered+=p.q>0
            adds+=p.add
            s=simulate(ticks201(o,false),h,Plan(o.at,q;source=:causal),ops)
            @assert s.stats.rejected==s.stats.risk==0
            early+=s.stats.counterfactual
            net+=s.stats.expected
            win+=s.stats.win
            fees+=s.stats.turnover*fee201
            worst=min(worst,s.stats.worst)
            dd+=sum(r.weight*r.cashdd for r in s.rows)
        end
        line209(io,g,side,mode,n,entered,adds,fmt209(early/n),fmt209(net/n/U201),
            fmt209(win/n),fmt209(fees/n/U201),net>=0 && net+fees>0 ? fmt209((1+fees/(net+fees))/2) : "NA",
            fmt209(worst/U201),fmt209(dd/n/U201))
    end
    String(take!(io))
end
function curve211()
    table211(["F$f"=>reduce(vcat,[tickets209(i,sample(@sprintf("D%03d-%03d",f,i)),10000,1000)
                                 for i=1:100]) for f=1:6])
end

module Legacy154
include("E154.jl")
end
const ids212=unique([1:8;4;5;15;31;42;68;90;107;123])
function tags212(q,x)
    basis=price=prev=0
    plus=minus=under=false
    for (a,y) in zip(q,x)
        if a*prev<=0
            basis=price
        else
            gain=prev*(price-basis)
            under |= gain<0
            if abs(a)>abs(prev)
                plus |= gain>0
                minus |= gain<0
                basis=price
            end
        end
        price+=y
        prev=a
    end
    (plus,minus,under)
end
function modes212()
    shift=Shock(:shift,[-1=>1,0=>2,1=>1])
    half=shock209(:size,.5;scope=e->e.kind==:entry)
    cap=shock209(:limit,0)
    ["base"=>Shock[],"joint"=>[shift],"half"=>[half],"limit"=>[cap],
     "both"=>[shift,cap],"smallLate"=>[half,shift],
     "miss"=>[Shock(:omit_trade,[false=>3,true=>1])]]
end
function curve212()
    io=IOBuffer()
    line209(io,"id,capital,mode,valid,V,noPlus,noMinus,noUnder,frozenN,rejected,risky,stillValid,held95,frozenMin,frozenMax")
    paths=Legacy154.artificial()
    pool=[Plan(i,[0;q...;0]) for (i,q) in enumerate(Iterators.product(ntuple(_->-2:2,5)...))]
    for id in ids212, c in (5,40)
        x=paths[id]
        h=Rules(capital=c,dd=.2,cap=2,fee=0.)
        tags=[tags212(p.q,x) for p in pool]
        frozen=Int[]
        target=0.
        for (mode,ops) in modes212()
            ss=map(pool) do p
                s=simulate(x,h,p,ops).rows
                bad=any(r->!isempty(r.errors),s)
                risk=any(r->isempty(r.errors) && r.risk,s)
                (;bad,risk,v=bad || risk ? -Inf : minimum(r.profit for r in s))
            end
            ok=findall(r->isfinite(r.v),ss)
            v=maximum(ss[i].v for i in ok)
            if mode=="base"
                target=.95v
                frozen=filter(i->ss[i].v>=target,ok)
            end
            b=[maximum(ss[i].v for i in ok if !tags[i][j]) for j in 1:3]
            f=ss[frozen]
            vals=[r.v for r in f if isfinite(r.v)]
            line209(io,id,c,mode,length(ok),v,b...,length(f),count(r->r.bad,f),count(r->r.risk,f),
                    length(vals),count(>=(target),vals),isempty(vals) ? "NA" : minimum(vals),
                    isempty(vals) ? "NA" : maximum(vals))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,f) in enumerate((curve209,curve210,curve211,curve212))
        write(joinpath(out,"E$(208+i).csv"),f())
    end
end
