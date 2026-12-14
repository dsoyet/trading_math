include("E070.jl")
function solve88(i,H;seconds=15.0)
    x=randn(Xoshiro(2110000+i),4098)
    n=4096
    row=only(filter(r->r.i==i && r.H==H,rows3("../phase2/E039-$(mod1(i,4)).csv")))
    @assert hash3(x)==row.hash
    prior=only(filter(r->r.e==39 && r.i==i && r.H==H,rows3("E067-$(mod1(i,4))-1.0.csv")))
    @assert prior.lo<prior.target
    y=read!(joinpath(old67,"E039-$i-$H.bin"),zeros(n))
    side=[abs(z)<1e-7 ? 0 : Int(sign(z)) for z in y]
    cap=[side[t]==0 ? 0. : H/max(H,-side[t]*x[t+1]) for t=1:n]
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"random_seed",0)
    set_attribute(m,"mip_rel_gap",1e-6)
    set_attribute(m,"mip_feasibility_tolerance",1e-8)
    set_time_limit_sec(m,seconds)
    @variable(m,0<=a[t=1:n]<=cap[t])
    @variable(m,0<=d[0:n]<=H)
    fix(d[0],0.;force=true)
    @constraint(m,[t=1:n],d[t]>=d[t-1]-side[t]*x[t+1]*a[t])
    @variable(m,v)
    @constraint(m,[j=-1:1],v<=sum(side[t]*x[t+j+1]*a[t] for t=1:n))
    @objective(m,Max,v)
    best=parse.(Int,split(prior.q,':'))
    bestv=prior.lo
    locked=Set{Int}()
    q=round.(Int,y*grid67)
    trace=String[]
    for it=1:12
        now()+Second(20)<limit3 || return nothing
        bad=exact67(x,q,0:0,H).bad
        fresh=setdiff(bad,locked)
        isempty(fresh) && break
        for t in fresh
            @assert side[t-1]==side[t]!=0
            z=@variable(m,binary=true)
            @constraint(m,a[t-1]<=cap[t-1]*(1-z))
            @constraint(m,a[t]<=a[t-1]+cap[t]*z)
            if cap[t]>cap[t-1]
                @constraint(m,a[t]+(cap[t]/cap[t-1]-1)*a[t-1]<=cap[t])
            end
            push!(locked,t)
        end
        optimize!(m)
        status=termination_status(m)
        if !has_values(m)
            push!(trace,"$status:no_solution")
            break
        end
        sol=clamp.(value.(a),0.,cap)
        q=side.*floor.(Int,grid67*(1-1e-5)*sol .+ 1e-6)
        for t in sort(collect(locked))
            if abs(q[t-1])<=1
                q[t-1]=0
            elseif abs(q[t-1])<abs(q[t])
                q[t]=side[t]*abs(q[t-1])
            end
        end
        z=exact67(x,q,0:0,H)
        push!(trace,join((status,objective_value(m),objective_bound(m),length(locked),length(z.bad),z.d/z.den),':'))
        println(i," ",H," ",it," ",last(trace))
        flush(stdout)
        if isempty(z.bad)
            if z.ok && z.v/z.den>bestv
                bestv=z.v/z.den
                best=q
            end
            break
        end
    end
    pass="unresolved"
    weight=lines="none"
    upper=prior.upper
    if bestv>=prior.target
        z=certify70(x,best,0:0,H)
        pass=z.pass ? "certified" : "unresolved"
        weight=z.weight
        lines=z.lines
    end
    (;i,H,lo=bestv,old=prior.lo,upper,target=prior.target,pass,weight,lines,trace=join(trace,'|'),q=join(best,':'))
end
function run88(pairs)
    for (i,H) in pairs
        file=joinpath(phase3,"E088-$(mod1(i,4)).csv")
        seen3(file,"$i,$H") && continue
        now()+Second(60)<limit3 || return
        z=solve88(i,H)
        isnothing(z) && return
        checkpoint3(file,z)
        println((i,H,z.lo,z.old,z.target,z.pass))
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    run88(isempty(ARGS) ? [(27,.5),(30,.25),(5,.25)] : [(i,.25) for i=parse(Int,only(ARGS)):4:32])
end
