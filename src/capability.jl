module TradingCapability
using Random
include("solve.jl")
include("cost.jl")
include("account.jl")
export Plan, Shock, Rules, causal, simulate, study, candidates, human

struct Plan
    id
    q::Vector{Float64}
    ready::Vector{Int}
    source::Symbol
    function Plan(id,q; source=:oracle, ready=source==:causal ? (1:length(q)+1) : ones(Int,length(q)+1))
        n=length(q)
        n>0 && length(ready)==n+1 && all(t->1<=ready[t]<=t,1:n+1) ||
            throw(ArgumentError("invalid clock"))
        v=collect(Float64,q)
        all(isfinite,v) || throw(ArgumentError("nonfinite position"))
        new(id,v,collect(Int,ready),source)
    end
end

causal(id,x,f)=Plan(id,[f(x[1:t-1]) for t in eachindex(x)];
                    ready=1:length(x)+1,source=:causal)

function events(p)
    out=NamedTuple[]
    trade=0
    prev=0.0
    for (t,q) in enumerate([p.q;0.0])
        q==prev && continue
        emit(kind,target)=push!(out,(;i=length(out)+1,trade,t,kind,target,ready=p.ready[t]))
        if sign(q)!=sign(prev)
            prev!=0 && emit(:exit,0.0)
            if q!=0
                trade+=1
                emit(:entry,q)
            end
        else
            emit(abs(q)>abs(prev) ? :add : :reduce,q)
        end
        prev=q
    end
    out
end

const timing=(:shift,:entry,:exit,:add,:reduce)
struct Shock
    kind::Symbol
    law::Vector{Pair}
    scope
    group
    factor
    pick
    function Shock(kind,law;scope=e->true,group=nothing,factor=nothing,pick=identity)
        kind in (timing...,:size,:flip,:omit_trade,:omit,:limit) ||
            throw(ArgumentError("unknown operator"))
        a=collect(law)
        w=Float64[last(z) for z in a]
        !isempty(a) && all(>(0),w) && isfinite(sum(w)) || throw(ArgumentError("weights"))
        w ./= sum(w)
        all(>(0),w) || throw(ArgumentError("weight underflow"))
        for z in a
            v=pick(first(z))
            ok=kind in timing || kind==:limit ? (v isa Integer && !(v isa Bool) &&
                typemin(Int)<=v<=typemax(Int) && (kind!=:limit || v>=0)) :
                kind==:size ? v isa Real && isfinite(v) && v>=0 : v isa Bool
            ok || throw(ArgumentError("invalid shock for $kind"))
        end
        if isnothing(group)
            group=kind in (:shift,:limit) ? e->0 :
                  kind in (:flip,:omit_trade) ? e->e.trade : e->e.i
        end
        new(kind,Pair[first(z)=>b for (z,b) in zip(a,w)],scope,group,factor,pick)
    end
end

function matches(k,e)
    k in (:flip,:omit_trade) && return e.kind==:entry
    k in (:omit,:limit) && return e.kind in (:add,:reduce)
    k==:size && return e.kind!=:exit
    k==:shift || k==e.kind
end

function compile_ops(es,ops)
    laws=Vector{Pair}[]
    keys=Dict{Any,Int}()
    steps=NamedTuple[]
    for (j,op) in enumerate(ops), e in es
        matches(op.kind,e) && op.scope(e) || continue
        key=(isnothing(op.factor) ? (:private,j) : (:shared,op.factor),op.group(e))
        d=get!(keys,key) do
            push!(laws,op.law)
            length(laws)
        end
        isequal(laws[d],op.law) || throw(ArgumentError("inconsistent shared law"))
        push!(steps,(;j,op,i=e.i,d))
    end
    laws,steps
end

function scenarios(laws,samples,seed)
    if samples==0
        return ((first.(a),prod(last,a;init=1.0)) for a in Iterators.product(laws...))
    end
    samples isa Int && samples>0 || throw(ArgumentError("samples"))
    rng=Xoshiro(seed)
    cdfs=[cumsum(last.(law)) for law in laws]
    for c in cdfs
        c[end]=1.0
    end
    draw()=[first(l[searchsortedlast(c,rand(rng))+1]) for (l,c) in zip(laws,cdfs)]
    ((draw(),1/samples) for _ in 1:samples)
end

function perturb(es,steps,draw)
    times=Int[e.t for e in es]
    targets=Float64[e.target for e in es]
    live=trues(length(es))
    counts=Dict{Tuple{Int,Int},Int}()
    log=NamedTuple[]
    for (;j,op,i,d) in steps
        live[i] || continue
        k=op.kind
        v=op.pick(draw[d])
        if k in timing
            times[i]=Base.checked_add(times[i],Int(v))
        elseif k==:size
            targets[i]*=v
        elseif k==:limit
            counts[j,d]=get(counts,(j,d),0)+1
            live[i]=counts[j,d]<=v
        elseif k==:omit
            live[i]=!v
        elseif v
            for b in eachindex(es)
                es[b].trade==es[i].trade || continue
                if k==:flip
                    targets[b]*=-1
                else
                    live[b]=false
                end
            end
        end
        push!(log,(;j,k,i,d,v,kept=live[i],time=times[i],target=targets[i]))
    end
    path=[merge(e,(t=times[i],target=targets[i])) for (i,e) in enumerate(es) if live[i]]
    path,log
end

function execute(x,h,path)
    n=length(x)
    q=zeros(n)
    errors=Symbol[]
    prev=0.0
    at=0
    previous_kind=:none
    lastside=0.0
    start=0
    trades=0
    for e in path
        t,a,k=e.t,e.target,e.kind
        1<=t<=n+1 || push!(errors,:outside)
        if t<at
            push!(errors,:order)
        elseif t==at && !((k==:add && previous_kind in (:entry,:add)) ||
                          (k==:entry && previous_kind==:exit && sign(a)==-lastside))
            push!(errors,:collision)
        end
        if k==:entry
            start=t
            trades+=1
        elseif k==:exit
            lastside=sign(prev)
            h.discrete && t-start<h.hold && push!(errors,:hold)
        elseif sign(a)!=sign(prev) || !(k==:add ? abs(a)>abs(prev) : abs(a)<abs(prev))
            push!(errors,:adjustment)
        end
        if !isfinite(a) || (k!=:exit && a==0) || abs(a)>h.cap ||
            (h.discrete && a!=0 && abs(a)!=h.cap)
            push!(errors,:position)
        end
        if isempty(errors) && t>at && at>0
            q[at:t-1].=prev
        end
        at,prev,previous_kind=t,a,k
    end
    if h.discrete && isempty(errors)
        trades>h.entries && push!(errors,:entries)
        count(!iszero,q)>h.active && push!(errors,:active)
    end
    isempty(errors) || return (;errors=unique(errors),q=missing,report=missing)
    report=account(x,q,h)
    all(isfinite,report.E) || error("account overflow")
    # E includes the last close fee. Restore the preceding mark for cash drawdown.
    peak=h.capital
    cashdd=0.0
    prev=0.0
    for t in eachindex(q)
        paid=report.E[t]-h.fee*abs(q[t]-prev)
        mark=paid+q[t]*x[t]
        cashdd=max(cashdd,peak-paid,peak-mark)
        peak=max(peak,mark)
        prev=q[t]
    end
    cashdd=max(cashdd,peak-report.E[end])
    active=count(!iszero,q)
    (;errors,q,report,cashdd,profit=report.profit,risk=report.violation>1e-7,
      holding=trades==0 ? 0.0 : active/trades,frequency=trades/n,turnover=turn(q))
end


function summarize(rows,target)
    mass(f)=sum(r.weight for r in rows if f(r);init=0.0)
    valid=filter(r->isempty(r.errors),rows)
    m=mass(r->isempty(r.errors))
    avg(f)=m==0 ? missing : sum(r.weight*f(r) for r in valid)/m
    win=avg(r->r.profit>0)
    loss=avg(r->r.profit<0)
    payoff=m==0 || win==0 || loss==0 ? missing :
        avg(r->max(r.profit,0))/win/(avg(r->max(-r.profit,0))/loss)
    worst=m==0 ? missing : minimum(r.profit for r in valid)
    worst_rows=findall(r->isempty(r.errors) && r.profit==worst,rows)
    (;rejected=mass(r->!isempty(r.errors)),counterfactual=mass(r->r.counterfactual),
      distribution=[(r.profit,r.weight/m) for r in valid],
      expected=avg(r->r.profit),worst,worst_rows,
      win,hit=avg(r->r.profit>=target),payoff,risk=avg(r->r.risk),
      maxcashdd=m==0 ? missing : maximum(r.cashdd for r in valid),
      maxdd=m==0 ? missing : maximum(r.report.dd for r in valid),
      holding=avg(r->r.holding),frequency=avg(r->r.frequency),turnover=avg(r->r.turnover))
end

function simulate(x,h,p::Plan,ops=();target=0.,samples=0,seed=201)
    length(x)==length(p.q) && all(isfinite,x) && isfinite(target) ||
        throw(ArgumentError("path or target"))
    h.capital>0 && isfinite(h.capital) && h.cap>0 && isfinite(h.cap) &&
        h.fee>=0 && isfinite(h.fee) && h.month>=1 && h.dd>=0 && h.leverage>=0 &&
        min(h.entries,h.active,h.streak,h.underwater)>=0 && h.hold>=1 &&
        !isnan(h.feedback) && (h.discrete || (h.hold==1 && min(h.entries,h.active)>=length(x))) ||
        throw(ArgumentError("invalid H1 rules"))
    es=events(p)
    ops=collect(ops)
    laws,steps=compile_ops(es,ops)
    rows=NamedTuple[]
    for (draw,weight) in scenarios(laws,samples,seed)
        weight>0 || error("joint mass underflow")
        path,log=perturb(es,steps,draw)
        counterfactual=any(e->e.t<e.ready,path)
        push!(rows,merge((;weight,draw,path,log,counterfactual),execute(x,h,path)))
    end
    (;plan=p,ops,seed,samples,target,rows,stats=summarize(rows,target))
end

# No probability distribution over plans is implied.
function candidates(x,h,plans,floor)
    [p for p in plans if begin
        s=simulate(x,h,p).stats
        s.rejected==0 && s.risk==0 && s.expected>=floor
    end]
end

function selectplans(frozen,behavior,objective,target,exclude_early,tol)
    objective in (:worst,:expected) || throw(ArgumentError("objective"))
    eligible=filter(frozen) do f
        s=f.stats
        s.rejected==0 && s.risk==0 && (!exclude_early || s.counterfactual==0)
    end
    value(f)=getproperty(f.stats,objective)
    function best(pool)
        isempty(pool) && return (value=missing,ids=Any[])
        v=maximum(value,pool)
        (;value=v,ids=[f.plan.id for f in pool if value(f)>=v-tol])
    end
    uses(f)=behavior(f.plan)
    unrestricted=best(eligible)
    with=best(filter(uses,eligible))
    banned=best(filter(!uses,eligible))
    cost=unrestricted.value-banned.value
    advantage=with.value-banned.value
    attainable=ismissing(unrestricted.value) ? missing : unrestricted.value>=target-tol
    necessary=ismissing(cost) || !attainable ? missing : banned.value<target-tol
    leader=ismissing(advantage) ? :undefined :
        abs(advantage)<=tol ? :tie : advantage>0 ? :with : :without
    (;objective,unrestricted,with,banned,cost,advantage,attainable,necessary,leader)
end

function study(x,h,plans,levels;behavior,objective=:worst,target=0.,exclude_early=false,
               tol=1e-7,samples=0,seed=201)
    pool=plans isa Plan ? [plans] : collect(plans)
    !isempty(pool) && allunique(p.id for p in pool) && isfinite(tol) && tol>=0 ||
        throw(ArgumentError("empty pool, duplicate plan id or tolerance"))
    isempty(levels) && throw(ArgumentError("empty levels"))
    reports=map(collect(levels)) do (precision,ops)
        frozen=[simulate(x,h,p,ops;target,samples,seed) for p in pool]
        reselected=selectplans(frozen,behavior,objective,target,exclude_early,tol)
        (;precision,frozen,reselected)
    end
    state(r)=(r.reselected.leader,r.reselected.attainable,r.reselected.necessary)
    boundaries=[(a.precision,b.precision) for (a,b) in zip(reports,Iterators.drop(reports,1))
                if !isequal(state(a),state(b))]
    (;reports,boundaries,target,exclude_early,tol,samples,seed)
end
end
