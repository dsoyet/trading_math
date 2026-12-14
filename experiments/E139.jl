include("E070.jl")
function solve139(i,src,x)
    n=4096
    H=.25
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"random_seed",0)
    set_attribute(m,"dual_feasibility_tolerance",1e-9)
    set_attribute(m,"primal_feasibility_tolerance",1e-9)
    set_time_limit_sec(m,10.)
    @variable(m,-1<=a[1:n]<=1)
    @variable(m,0<=d[0:n]<=H)
    fix(d[0],0.;force=true)
    @constraint(m,[t=1:n],d[t]>=d[t-1]-x[t+1]*a[t])
    @variable(m,v)
    @constraint(m,[j=-1:1],v<=sum(x[t+j+1]*a[t] for t=1:n))
    @objective(m,Max,v)
    y=parse.(Int,split(src.q,':'))
    q=round.(Int,grid67*read!(joinpath(old67,"E039-$i-$H.bin"),zeros(n)))
    trace=String[]
    forced=Set{Tuple{Int,Int}}()
    runs=0
    for it=1:40
        now()+Second(30)<limit3 || return nothing
        added=0
        for t in exact67(x,q,0:0,H).bad
            s=sign(q[t])
            (t,s) in forced && continue
            push!(forced,(t,s))
            if s*y[t-1]<=0
                @constraint(m,s*a[t-1]<=0)
            elseif s*y[t]<=s*y[t-1]
                @constraint(m,s*(a[t]-a[t-1])<=0)
            else
                j=t-1
                while j>1 && s*y[j-1]>0
                    j-=1
                end
                j>1 && @constraint(m,s*a[j-1]<=0)
                z=@variable(m,lower_bound=0)
                @constraint(m,[l=j:t-1],a[l]==(y[l]/grid67)*z)
                runs+=1
            end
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
        test=exact67(x,q,0:0,H)
        push!(trace,join((status,objective_value(m),length(forced),runs,length(test.bad),test.d/test.den),':'))
        if isempty(test.bad)
            test.ok && test.v/test.den>src.lo && (y=q)
            break
        end
    end
    y,join(trace,'|')
end
function witness139(i,src,x,ans)
    H=.25
    best,trace=ans
    z=exact67(x,best,0:0,H)
    @assert z.ok && isempty(z.bad)
    lo=z.v/z.den
    @assert lo>=src.lo
    pass="unresolved"
    weight=lines="none"
    if lo>=src.target
        z=certify70(x,best,0:0,H)
        pass=z.pass ? "certified" : "unresolved"
        weight=z.weight
        lines=z.lines
    end
    (;i,H,lo,old=src.lo,upper=src.upper,target=src.target,pass,weight,lines,trace,q=join(best,':'))
end
function run139(part)
    path=joinpath(phase3,"E139-$part.csv")
    for src in rows3("E091-$part.csv")
        i=src.i
        src.pass=="unresolved" || continue
        seen3(path,"$i,0.25") && continue
        now()+Minute(8)<limit3 || return
        row=only(filter(r->r.i==i && r.H==.25,rows3("../phase2/E039-$part.csv")))
        x=randn(Xoshiro(2110000+i),4098)
        @assert hash3(x)==row.hash
        ans=solve139(i,src,x)
        isnothing(ans) && return
        z=witness139(i,src,x,ans)
        checkpoint3(path,z)
        println((i,z.lo-z.old,z.target-z.lo,z.pass,last(split(z.trace,'|'))))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && foreach(run139,parse.(Int,ARGS))
