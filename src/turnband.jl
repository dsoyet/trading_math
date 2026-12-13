# Column generation. LP maximizes signed TV of a mixture of complete paths.
# For the reward direction the mixture is only a relaxation; replay its mean.
function rewarddp(g)
    n=length(g)
    a=b=0.
    pre=Matrix{Int8}(undef,2,n)
    for t=1:n
        # Internal TV coefficient +1. At the first point both costs are +1.
        if t==1
            a,b=1-g[t],1+g[t]
            continue
        end
        pre[1,t]=a>=b+2 ? 1 : 2
        pre[2,t]=b>=a+2 ? 2 : 1
        a,b=max(a,b+2)-g[t],max(b,a+2)+g[t]
    end
    j=a>=b ? 1 : 2
    q=zeros(n)
    for t=n:-1:1
        q[t]=j==1 ? -1 : 1
        t>1 && (j=pre[j,t])
    end
    @assert abs(dot(g,q)+turn(q)-max(a,b)-1)<1e-7*max(1.,max(a,b))
    (;q,v=max(a,b)+1)
end
function column_band(r,k,base,alpha,metric;atol=1e-7,limit=1200)
    @assert metric in (-1,1) && 0<alpha<1
    n=length(r)-2k
    m=2k+1
    model=labmodel()
    set_attribute(model,"presolve","off")
    floorlo=alpha*base.lower/n
    floorhi=alpha*max(base.upper,base.lower)/n
    target=floorhi+min(1e-8,(base.lower/n-floorhi)/2)
    @assert floorlo<=floorhi<target
    q0=base.q
    @variable(model,start>=0)
    @constraint(model,mass,start==1)
    profit=spectrum(r,q0)./n
    rows=@constraint(model,[i=1:m],profit[i]*start>=target)
    @objective(model,Max,metric*(turn(q0)/n)*start)
    weights=[start]
    paths=Vector{Int8}[]
    modelvalue=lower=metric*turn(q0)/n
    best=copy(q0)
    upper=metric==1 ? 2. : 0.
    status="ITERATION_BOUND"
    iterations=0
    for it=1:limit
        iterations=it
        optimize!(model)
        assert_is_solved_and_feasible(model;dual=true)
        modelvalue=objective_value(model)
        w=max.(dual.(rows),0.)
        mix=zeros(n)
        for j=1:m
            @views mix.+=w[j].*r[j:j+n-1]
        end
        sol=metric==1 ? rewarddp(mix) : pathdp(mix,1.)
        upper=min(upper,sol.v/n-sum(w)*floorlo)
        if it==1 || it%10==0 || upper-modelvalue<atol || it==limit || sol.v/n-sum(w)*target-modelvalue<1e-8
            co=max.(value.(weights),0.)
            co./=sum(co)
            x=q0.*co[1]
            for j in eachindex(paths)
                co[j+1]>0 && (x.+=co[j+1].*paths[j])
            end
            x=clamp.(x,-1.,1.)
            if minimum(spectrum(r,x))/n>=floorhi && metric*turn(x)/n>lower
                best=x
                lower=metric*turn(x)/n
            end
        end
        @assert upper>=lower-1e-7 (lower,upper)
        if upper-modelvalue<atol
            status="RELAXATION_TOL"
            break
        end
        # The master floor is intentionally slightly stricter than the bound.
        if sol.v/n-sum(w)*target-modelvalue<1e-8
            status="MASTER_TOL"
            break
        end
        p=spectrum(r,sol.q)./n
        col=@variable(model,lower_bound=0)
        set_normalized_coefficient(mass,col,1.)
        for j=1:m
            set_normalized_coefficient(rows[j],col,p[j])
        end
        set_objective_coefficient(model,col,metric*turn(sol.q)/n)
        push!(weights,col)
        push!(paths,Int8.(sol.q))
    end
    pay=[sum(best[t]*r[t+j-1] for t=1:n)/n for j=1:m]
    margin=minimum(pay)-floorhi
    @assert maximum(abs,best)<=1 && margin>=-1e-9
    (;lower,upper,gap=upper-lower,margin,status,iterations,relax=modelvalue,q=best)
end
