# H1: independent accounting and feasibility checks. See CONSTRAINTS.md.
Base.@kwdef struct Rules
    capital::Float64=25.
    fee::Float64=.05
    cap::Float64=1.
    dd::Float64=Inf
    leverage::Float64=Inf
    discrete::Bool=false
    hold::Int=1
    entries::Int=typemax(Int)
    active::Int=typemax(Int)
    month::Int=21
    no3::Bool=false
    rolling::Bool=false
    streak::Int=typemax(Int)
    underwater::Int=typemax(Int)
    feedback::Float64=-Inf
end
function longest(flags)
    run=best=0
    for a in flags
        run=a ? run+1 : 0
        best=max(run,best)
    end
    best
end
function account(x,q,h;tol=1e-7)
    @assert length(x)==length(q)
    cash=peak=h.capital
    dd=lev=prev=0.
    E=[cash]
    levfail=0.
    for t in eachindex(q)
        cash-=h.fee*abs(q[t]-prev)
        for a in (0.,q[t]*x[t])
            cash+=a
            peak=max(peak,cash)
            dd=max(dd,1-cash/peak)
            lev=max(lev,q[t]==0 ? 0. : cash>0 ? 100abs(q[t])/cash : Inf)
            if isfinite(h.leverage)
                levfail=max(levfail,100abs(q[t])-h.leverage*cash)
            end
        end
        prev=q[t]
        if t==length(q)
            cash-=h.fee*abs(prev)
            dd=max(dd,1-cash/peak)
        end
        push!(E,cash)
    end
    months=diff(E[1:h.month:end])
    three=[sum(months[j-2:j]) for j=3:length(months)]
    no3error=maximum((-maximum(months[j-2:j]) for j=3:length(months));init=0.)
    streak=longest(diff(E).< -tol)
    under=longest(E.<accumulate(max,E).-tol)
    violation=max(0.,dd-h.dd,levfail,h.no3 ? no3error : 0.,
        h.rolling ? -minimum(three;init=0.) : 0.,h.feedback-minimum(months;init=Inf),
        streak>h.streak ? 1. : 0.,under>h.underwater ? 1. : 0.)
    (;profit=cash-h.capital,dd,lev,streak,under,months,no3error,
     minrolling=minimum(three;init=Inf),violation,E)
end
function replay(r,k,q,h,shifts)
    n=length(q)
    @assert n==length(r)-2k
    reports=[account(view(r,j:j+n-1),q,h) for j=1:2k+1]
    gains=spectrum(r,q).-h.fee*turn(q)
    @assert maximum(abs.(gains.-getproperty.(reports,:profit)))<1e-7
    v=max(0.,maximum(abs,q)-h.cap,maximum((reports[j+k+1].violation for j in shifts);init=0.))
    if h.discrete
        dirs=sign.(q)
        starts=[i for i=1:n if dirs[i]!=0 && (i==1 || dirs[i]!=dirs[i-1])]
        valid=all(i->i+h.hold-1<=n && all(==(dirs[i]),dirs[i:i+h.hold-1]),starts)
        v=max(v,maximum(abs.(q.-h.cap.*dirs)),valid ? 0. : 1.,
            length(starts)-h.entries,count(!iszero,q)-h.active)
    end
    (;reports,lo=minimum(gains),violation=v,passed=count(z->z.violation<=1e-7,reports))
end
function runvars!(model,q,h)
    n=length(q)
    @variable(model,side[1:n,1:2],Bin)
    @variable(model,start[1:n,1:2],Bin)
    for i=1:n
        @constraint(model,q[i]==h.cap*(side[i,1]-side[i,2]))
        @constraint(model,side[i,1]+side[i,2]<=1)
        for j=1:2
            last=i==1 ? 0 : side[i-1,j]
            @constraint(model,start[i,j]>=side[i,j]-last)
            @constraint(model,start[i,j]<=side[i,j])
            @constraint(model,start[i,j]<=1-last)
            if i+h.hold-1>n
                fix(start[i,j],0;force=true)
            else
                for t=i+1:i+h.hold-1
                    @constraint(model,side[t,j]>=start[i,j])
                end
            end
        end
    end
    h.entries<n && @constraint(model,sum(start)<=h.entries)
    h.active<n && @constraint(model,sum(side)<=h.active)
    return side,start
end
function witness!(model,events,width,M)
    n=length(events)
    n<width && return
    choose=@variable(model,[1:n],binary=true)
    for j=1:n
        @constraint(model,events[j]>=-M*(1-choose[j]))
        j>=width && @constraint(model,sum(choose[j-width+1:j])>=1)
    end
end
function impose!(model,x,q,u,h)
    n=length(q)
    E=@variable(model,[1:n])
    peak=isfinite(h.dd) ? @variable(model,[1:n],lower_bound=h.capital) : nothing
    for t=1:n
        last=t==1 ? h.capital : E[t-1]
        a=last-h.fee*u[t]
        b=a+x[t]*q[t]
        @constraint(model,E[t]==b-(t==n ? h.fee*u[n+1] : 0))
        if isfinite(h.dd)
            old=t==1 ? h.capital : peak[t-1]
            @constraint(model,peak[t]>=old)
            @constraint(model,peak[t]>=b)
            @constraint(model,a>=(1-h.dd)*old)
            @constraint(model,E[t]>=(1-h.dd)*peak[t])
        end
        if isfinite(h.leverage)
            for e in (a,b), dir in (-1,1)
                @constraint(model,100dir*q[t]<=h.leverage*e)
            end
        end
    end
    M=2sum(abs,x)+2h.fee*(n+1)+1
    daily=[h.capital;E]
    monthly=diff(daily[1:h.month:end])
    if h.rolling
        for t=3:length(monthly)
            @constraint(model,sum(monthly[t-2:t])>=0)
        end
    end
    if isfinite(h.feedback)
        for z in monthly
            @constraint(model,z>=h.feedback)
        end
    end
    h.no3 && witness!(model,monthly,3,M)
    h.streak<n && witness!(model,diff(daily),h.streak+1,M)
    if h.underwater<n
        top=@variable(model,[1:n],lower_bound=h.capital)
        for t=1:n
            last=t==1 ? h.capital : top[t-1]
            @constraint(model,top[t]>=last)
            @constraint(model,top[t]>=E[t])
        end
        witness!(model,E.-top,h.underwater+1,M)
    end
end
function human(r,k,h;shifts=collect(-k:k),seconds=60.,ipm=false,restriction=nothing)
    n=length(r)-2k
    @assert n>0 && k>=0 && all(j->j in -k:k,shifts)
    @assert h.fee>=0 && 0<h.cap<=1 && h.capital>0 && (0<=h.dd<1 || h.dd==Inf)
    @assert h.month>=1 && h.streak>=0 && h.underwater>=0 && h.hold>=1
    @assert h.discrete || (h.hold==1 && min(h.entries,h.active)>=n)
    model=labmodel()
    ipm && set_attribute(model,"solver","ipm")
    set_time_limit_sec(model,seconds)
    set_attribute(model,"mip_rel_gap",1e-9)
    set_attribute(model,"mip_abs_gap",1e-9)
    set_attribute(model,"mip_feasibility_tolerance",1e-8)
    @variable(model,-h.cap<=q[1:n]<=h.cap)
    u=tvvars(model,q)
    @assert isnothing(restriction) || h.discrete
    if h.discrete
        state,entries=runvars!(model,q,h)
        isnothing(restriction) || restriction(model,state,entries)
    end
    @variable(model,z)
    for j=1:2k+1
        @constraint(model,z<=sum(q[t]*r[t+j-1] for t=1:n))
        if j-k-1 in shifts && (isfinite(h.dd) || isfinite(h.leverage) || h.no3 || h.rolling ||
            isfinite(h.feedback) || h.streak<n || h.underwater<n)
            impose!(model,view(r,j:j+n-1),q,u,h)
        end
    end
    @objective(model,Max,z-h.fee*sum(u))
    optimize!(model)
    status=termination_status(model)
    sec=solve_time(model)
    if status==JuMP.MOI.INFEASIBLE
        return (;status,sec,q=nothing,lo=-Inf,hi=-Inf,gap=missing,violation=missing,check=nothing)
    end
    @assert status in (JuMP.MOI.OPTIMAL,JuMP.MOI.TIME_LIMIT) status
    bound=objective_bound(model)
    if has_values(model)
        a=value.(q)
        x=h.discrete ? h.cap.*round.(a./h.cap) : clamp.(a,-h.cap,h.cap)
        raw=maximum(abs,x-a)
        chk=replay(r,k,x,h,shifts)
        violation=max(raw,chk.violation)
        @assert violation<=1e-6 && chk.lo>=objective_value(model)-1e-6 (status,violation,chk.lo,objective_value(model))
    elseif !isfinite(h.feedback) && isnothing(restriction)
        x=zeros(n)
        chk=replay(r,k,x,h,shifts)
        violation=chk.violation
    else
        return (;status,sec,q=nothing,lo=-Inf,hi=bound,gap=Inf,violation=missing,check=nothing)
    end
    @assert chk.lo<=bound+1e-6 (chk.lo,bound)
    (;status,sec,q=x,lo=chk.lo,hi=bound,gap=abs(bound-chk.lo),violation,check=chk)
end
