include("E070.jl")
function case137(i)
    H=.25
    n=4096
    src=only(filter(r->r.i==i,rows3("E091-$(mod1(i,4)).csv")))
    @assert src.pass=="unresolved"
    row=only(filter(r->r.i==i && r.H==H,rows3("../phase2/E039-$(mod1(i,4)).csv")))
    x=randn(Xoshiro(2110000+i),n+2)
    @assert hash3(x)==row.hash
    best=parse.(Int,split(src.q,':'))
    incumbent=exact67(x,best,0:0,H)
    @assert incumbent.ok && isempty(incumbent.bad)
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"random_seed",0)
    set_attribute(m,"mip_rel_gap",1e-7)
    set_attribute(m,"mip_feasibility_tolerance",1e-9)
    set_time_limit_sec(m,20.)
    cap(t,s)=H/max(H,-s*x[t+1])
    @variable(m,-cap(t,-1)<=a[t=1:n]<=cap(t,1))
    @variable(m,0<=d[0:n]<=H)
    fix(d[0],0.;force=true)
    @constraint(m,[t=1:n],d[t]>=d[t-1]-x[t+1]*a[t])
    @variable(m,v)
    @constraint(m,[j=-1:1],v<=sum(x[t+j+1]*a[t] for t=1:n))
    @objective(m,Max,v)
    prev=read!(joinpath(old67,"E039-$i-$H.bin"),zeros(n))
    q=round.(Int,prev*grid67)
    trace=String[]
    pairs=Set{Tuple{Int,Int}}()
    for it=1:12
        now()+Second(40)<limit3 || return nothing
        added=0
        for t in exact67(x,q,0:0,H).bad
            s=sign(q[t])
            (t,s) in pairs && continue
            u,w=cap(t-1,s),cap(t,s)
            z=@variable(m,binary=true)
            @constraint(m,s*a[t-1]<=u*(1-z))
            @constraint(m,s*(a[t]-a[t-1])<=(w+cap(t-1,-s))*z)
            if w>u
                @constraint(m,s*(a[t]+(w/u-1)*a[t-1])<=w)
            end
            push!(pairs,(t,s))
            added+=1
        end
        added==0 && break
        optimize!(m)
        status=termination_status(m)
        if !has_values(m)
            push!(trace,"$status:no_solution")
            break
        end
        q=round.(Int,grid67*(1-1e-5)*clamp.(value.(a),-1.,1.))
        b=exact67(x,q,0:0,H)
        push!(trace,join((status,objective_value(m),objective_bound(m),length(pairs),length(b.bad),b.d/b.den),':'))
        println((i,it,last(trace)))
        flush(stdout)
        if isempty(b.bad)
            if b.ok && b.v>incumbent.v
                incumbent=b
                best=q
            end
            break
        end
    end
    lo=incumbent.v/incumbent.den
    pass="unresolved"
    weight=lines="none"
    if lo>=src.target
        z=certify70(x,best,0:0,H)
        pass=z.pass ? "certified" : "unresolved"
        weight=z.weight
        lines=z.lines
    end
    (;i,H,lo,old=src.lo,upper=src.upper,target=src.target,pass,weight,lines,trace=join(trace,'|'),q=join(best,':'))
end
function run137(ids)
    for i in ids
        path=joinpath(phase3,"E137-$(mod1(i,4)).csv")
        seen3(path,"$i,0.25") && continue
        now()+Minute(6)<limit3 || return
        z=case137(i)
        isnothing(z) && return
        checkpoint3(path,z)
        println((i,z.lo,z.target,z.pass))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run137(parse.(Int,ARGS))
