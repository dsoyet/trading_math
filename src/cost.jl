# Requires solve.jl. Single-scenario DP on {-1,0,1}; no switching at ties preferred only by order.
turn(q)=sum(abs,diff([0.;q;0.]))
function pathdp(g,c)
    @assert c>=0
    choices=(0,-1,1)
    prev=[0.,-Inf,-Inf]
    nxt=zeros(3)
    back=Matrix{Int8}(undef,3,length(g))
    for (t,x) in enumerate(g)
        for (j,y) in enumerate(choices)
            val,idx=findmax(ntuple(i->prev[i]-c*abs(y-choices[i]),3))
            nxt[j]=val+y*x
            back[j,t]=idx
        end
        prev,nxt=nxt,prev
    end
    v,j=findmax(prev.-[0.,c,c])
    q=zeros(length(g))
    for t=length(g):-1:1
        q[t]=choices[j]
        j=back[j,t]
    end
    @assert abs(dot(q,g)-c*turn(q)-v)<1e-8*max(1,abs(v))
    (;v,q)
end
function labmodel()
    model=Model(HiGHS.Optimizer)
    set_silent(model)
    for key in ("primal_feasibility_tolerance","dual_feasibility_tolerance")
        set_attribute(model,key,1e-9)
    end
    model
end
function tvvars(model,q)
    n=length(q)
    x=[0.;q;0.]
    @variable(model,0<=u[1:n+1]<=2)
    for t=1:n+1
        @constraint(model,u[t]>=x[t+1]-x[t])
        @constraint(model,u[t]>=x[t]-x[t+1])
    end
    u
end

# mode :net maximizes guaranteed net profit. :stop maximizes gross per unit TV.
# Other modes maximize signed mean exposure or negative TV under a profit floor.
function costlp(r,k,c;mode=:net,floorval=0.)
    m=2k+1
    n=length(r)-2k
    @assert n>0 && k>=0 && c>=0 && mode in (:net,:stop,:long,:short,:mintv)
    model=labmodel()
    @variable(model,-1<=q[1:n]<=1)
    u=tvvars(model,q)
    @expression(model,gross[j=1:m],sum(q[t]*r[t+j-1] for t=1:n))
    d=mode==:long ? 1/n : mode==:short ? -1/n : 0.
    b=mode==:mintv ? 1. : 0.
    if mode in (:net,:stop)
        @variable(model,z)
        rows=@constraint(model,[j=1:m],gross[j]>=z)
        if mode==:stop
            @assert c==0
            @constraint(model,sum(u)<=1)
        end
        @objective(model,Max,z-c*sum(u))
    else
        rows=@constraint(model,[j=1:m],gross[j]-c*sum(u)>=floorval)
        @objective(model,Max,d*sum(q)-b*sum(u))
    end
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    x=value.(q)
    w=dual.(rows)
    violation=max(0.,maximum(abs,x)-1,-minimum(w))
    x=clamp.(x,-1.,1.)
    w=max.(w,0.)
    if mode in (:net,:stop)
        violation=max(violation,abs(sum(w)-1))
        w./=sum(w)
    end
    mix=[dot(w,view(r,t:t+m-1)) for t=1:n]
    if mode==:stop
        violation=max(violation,turn(x)-1)
        x./=max(1.,turn(x))
        lo=minimum(spectrum(r,x))
        p=[0.;cumsum(mix)]
        hi=(maximum(p)-minimum(p))/2
    elseif mode==:net
        lo=minimum(spectrum(r,x))-c*turn(x)
        hi=pathdp(mix,c).v
    else
        violation=max(violation,floorval-minimum(spectrum(r,x))+c*turn(x))
        lo=d*sum(x)-b*turn(x)
        hi=pathdp(mix.+d,b+c*sum(w)).v-floorval*sum(w)
    end
    obj=objective_value(model)
    gap=max(abs(hi-lo),abs(obj-lo),abs(obj-hi))
    @assert violation<=2e-7 && gap<=2e-7*max(1.,abs(obj)) (mode,violation,gap,lo,hi,obj)
    (;q=x,w,lo,hi,gap,violation,status=termination_status(model),seconds=solve_time(model))
end
