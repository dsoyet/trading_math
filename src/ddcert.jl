# Independent reduced LP for H1 drawdown only. Index 1 denotes pre-trade 0.
function bounddp(g,c)
    n=length(g)
    @assert minimum(c)>=0 && length(c)==n+1
    a,b,d=-Inf,0.,-Inf
    for i=1:n
        y=g[i]
        p=c[i]
        a,b,d=max(a,b-p,d-2p)-y,max(a-p,b,d-p),max(d,b-p,a-2p)+y
    end
    max(a-c[end],b,d-c[end])
end
function ddcheck(r,k,dd,shifts;capital=25.,fee=.05,ipm=false,floorpair=nothing,amount=0.,cuts=nothing)
    @assert (0<dd<1 && amount==0) || (dd==0 && amount>0)
    budget=capital*dd+amount
    n=length(r)-2k
    m=2k+1
    J=collect(shifts)
    model=labmodel()
    if ipm
        set_attribute(model,"solver","ipm")
        set_attribute(model,"presolve","off")
    end
    @variable(model,-1<=q[1:n]<=1)
    @variable(model,0<=u[1:n+1]<=2)
    @variable(model,z)
    padded=[0.;q;0.]
    for t=1:n+1, s in (-1,1)
        @constraint(model,u[t]>=s*(padded[t+1]-padded[t]))
    end
    scen=@constraint(model,[j=1:m],sum(q[t]*r[t+j-1] for t=1:n)>=z)
    @variable(model,E[J,0:n])
    @variable(model,M[J,0:n])
    for j in J
        fix(E[j,0],capital)
        fix(M[j,0],capital)
        for t=1:n
            @constraint(model,E[j,t]-E[j,t-1]==q[t]*r[t+j+k]-fee*u[t])
            @constraint(model,M[j,t]>=M[j,t-1])
        end
    end
    top=@constraint(model,[j=J,t=1:n],M[j,t]>=E[j,t])
    floorrow=@constraint(model,[j=J,t=0:n],E[j,t]-fee*u[t+1]>=(1-dd)*M[j,t]-amount)
    extra=ConstraintRef[]
    if !isnothing(cuts)
        for (terms,rhs) in cuts
            @assert rhs>=0
            push!(extra,@constraint(model,sum(b*q[t] for (t,b) in terms)<=rhs))
        end
    end
    if isnothing(floorpair)
        @objective(model,Max,z-fee*sum(u))
    else
        @constraint(model,z-fee*sum(u)>=floorpair[2])
        @objective(model,Max,-sum(u))
    end
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    w=max.(dual.(scen),0.)
    isnothing(floorpair) && (w./=sum(w))
    gross=[dot(w,view(r,t:t+m-1)) for t=1:n]
    cost=fill(isnothing(floorpair) ? fee : 1+fee*sum(w),n+1)
    offset=isnothing(floorpair) ? 0. : -sum(w)*floorpair[1]
    for j in J
        mu=[max(0.,dual(floorrow[j,t])) for t=0:n]
        offset+=budget*sum(mu)
        cost.+=fee.*mu
        carry=suffix=0.
        for t=n:-1:1
            mass=(1-dd)*mu[t+1]+carry
            nu=clamp(dual(top[j,t]),0.,mass)
            carry=mass-nu
            suffix+=mu[t+1]-nu
            @assert suffix>=-1e-7
            gross[t]+=suffix*r[t+j+k]
            cost[t]+=fee*suffix
        end
    end
    for (idx,row) in enumerate(extra)
        mu=max(0.,-dual(row))
        terms,rhs=cuts[idx]
        offset+=mu*rhs
        for (t,b) in terms
            gross[t]-=mu*b
        end
    end
    hi=offset+bounddp(gross,cost)
    x=clamp.(value.(q),-1.,1.)
    h=Rules(;capital,fee,dd=amount>0 ? Inf : dd)
    chk=replay(r,k,x,h,J)
    # A radial correction yields a feasible lower bound even for small overshoots.
    req=0.
    for j in J
        p=peak=prev=0.
        for t=1:n
            p-=fee*abs(x[t]-prev)
            req=max(req,((1-dd)*peak-p))
            p+=r[t+j+k]*x[t]
            peak=max(peak,p)
            req=max(req,((1-dd)*peak-p))
            prev=x[t]
        end
        req=max(req,((1-dd)*peak-p+fee*abs(prev)))
    end
    shrink=req<=budget ? 1. : budget/req
    x.*=shrink
    checked=replay(r,k,x,h,J)
    if amount>0
        chk=merge(chk,(violation=max(chk.violation,absdraw(r,k,x./shrink,J,fee)-amount),))
        checked=merge(checked,(violation=max(checked.violation,absdraw(r,k,x,J,fee)-amount),))
    end
    if !isnothing(cuts)
        err=maximum((sum(b*x[t] for (t,b) in terms)-rhs for (terms,rhs) in cuts);init=0.)
        checked=merge(checked,(violation=max(checked.violation,err),))
    end
    if !isnothing(floorpair)
        return (;lo=-hi,hi=turn(x),margin=checked.lo-floorpair[2],shrink,raw=chk.violation,violation=checked.violation,
           sec=solve_time(model),status=termination_status(model),q=x,weights=w)
    end
    @assert checked.violation<1e-9 && checked.lo<=hi+1e-7
    (;lo=checked.lo,hi,shrink,raw=chk.violation,violation=checked.violation,
     sec=solve_time(model),status=termination_status(model),q=x,weights=w)
end

function absdraw(r,k,x,J,fee)
    charges=fee.*abs.(diff([0.;x;0.]))
    maximum(J) do j
        pnl=x.*r[1+k+j:end-k+j]
        events=[0.;vec(permutedims(hcat(-charges[1:end-1],pnl)));-charges[end]]
        e=cumsum(events)
        maximum(accumulate(max,e).-e)
    end
end
