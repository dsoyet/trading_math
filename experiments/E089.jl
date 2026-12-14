include("E070.jl")
function solve89(i)
    n=4096
    H=.25
    x=randn(Xoshiro(2110000+i),4098)
    src=only(filter(r->r.i==i && r.H==H,rows3("E088-$(mod1(i,4)).csv")))
    @assert src.pass=="unresolved"
    prev=read!(joinpath(old67,"E039-$i-$H.bin"),zeros(n))
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"primal_feasibility_tolerance",1e-9)
    set_attribute(m,"dual_feasibility_tolerance",1e-9)
    set_time_limit_sec(m,10.)
    @variable(m,-1<=a[1:n]<=1)
    @variable(m,0<=d[0:n]<=H)
    fix(d[0],0.;force=true)
    @constraint(m,[t=1:n],d[t]>=d[t-1]-x[t+1]*a[t])
    @variable(m,v)
    @constraint(m,[j=-1:1],v<=sum(x[t+j+1]*a[t] for t=1:n))
    @objective(m,Max,v)
    cap(t,s)=H/max(H,-s*x[t+1])
    hinted=Set{Tuple{Int,Int}}()
    fixed=Set{Tuple{Int,Int}}()
    q=round.(Int,prev*grid67)
    best=parse.(Int,split(src.q,':'))
    lo=src.lo
    trace=String[]
    for it=1:30
        now()+Second(15)<limit3 || return nothing
        bad=exact67(x,q,0:0,H).bad
        isempty(bad) && break
        for t in bad
            s=sign(q[t])
            u=cap(t-1,s)
            w=cap(t,s)
            if (t,s) in fixed
                @constraint(m,a[t-1]==0)
            elseif w>u+1e-10 && !((t,s) in hinted)
                @constraint(m,s*(a[t]+(w/u-1)*a[t-1])<=w)
                push!(hinted,(t,s))
            else
                if abs(q[t-1])<=u*grid67/2
                    @constraint(m,s*a[t-1]<=0)
                else
                    @constraint(m,s*a[t]<=s*a[t-1])
                end
                push!(fixed,(t,s))
            end
        end
        optimize!(m)
        if !is_solved_and_feasible(m)
            push!(trace,string(termination_status(m)))
            break
        end
        q=round.(Int,grid67*(1-1e-5)*clamp.(value.(a),-1.,1.))
        proof=exact67(x,q,0:0,H)
        push!(trace,join((termination_status(m),objective_value(m),length(hinted),length(fixed),length(proof.bad),proof.d/proof.den),':'))
        if isempty(proof.bad) && proof.ok && proof.v/proof.den>lo
            lo=proof.v/proof.den
            best=q
        end
    end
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
function run89(ids)
    path=joinpath(phase3,"E089.csv")
    for i in ids
        seen3(path,"$i,0.25") && continue
        now()+Second(60)<limit3 || return
        z=solve89(i)
        isnothing(z) && return
        checkpoint3(path,z)
        println((i,z.lo,z.old,z.target,z.pass,last(split(z.trace,'|'))))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run89(isempty(ARGS) ? [5,2,6] : parse.(Int,ARGS))
