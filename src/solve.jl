using JuMP, HiGHS, LinearAlgebra
analytic(r)=(v=sum(abs,r),q=sign.(r))
function spectrum(r,q)
    [dot(q,view(r,j:j+length(q)-1)) for j=1:length(r)-length(q)+1]
end

# r includes exactly K observations on each side.
function robust(r,K,method=:primal)
    n=length(r)-2K
    m=2K+1
    @assert K>=0 && n>0 && all(isfinite,r)
    model=Model(HiGHS.Optimizer)
    set_silent(model)
    for key in ("primal_feasibility_tolerance","dual_feasibility_tolerance")
        set_attribute(model,key,1e-9)
    end
    if method==:primal
        @variable(model,-1<=x[1:n]<=1)
        @variable(model,z)
        c=@constraint(model,[j=1:m],sum(r[t+j-1]*x[t] for t=1:n)>=z)
        @objective(model,Max,z)
    elseif method==:dual
        @variable(model,w[1:m]>=0)
        @variable(model,u[1:n])
        @constraint(model,sum(w)==1)
        @expression(model,b[t=1:n],sum(w[j]*r[t+j-1] for j=1:m))
        pos=@constraint(model,[t=1:n],u[t]>=b[t])
        neg=@constraint(model,[t=1:n],u[t]>=-b[t])
        @objective(model,Min,sum(u))
    else
        error("unknown method")
    end
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    v=objective_value(model)
    q=method==:primal ? value.(x) : dual.(pos).-dual.(neg)
    λ=method==:primal ? dual.(c) : value.(w)
    violation=max(0.,maximum(abs,q)-1,-minimum(λ),abs(sum(λ)-1))
    @assert violation<=1e-7
    q=clamp.(q,-1.,1.)
    λ=max.(λ,0.)
    λ ./= sum(λ)
    profits=spectrum(r,q)
    upper=sum(abs(dot(λ,view(r,t:t+m-1))) for t=1:n)
    lower=minimum(profits)
    err=max(abs(v-lower),abs(upper-v),abs(upper-lower))
    @assert err<=1e-7*max(1.,abs(v)) && lower>=-1e-7 (v,lower,upper)
    (;v,q,λ,profits,lower,upper,err,violation,seconds=solve_time(model),status=termination_status(model))
end
