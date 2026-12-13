include("human_common.jl")
function recover(r,k,h,js,method;seconds=45.)
    n=length(r)-2k
    width=h.underwater+1
    model=labmodel()
    set_attribute(model,"mip_feasibility_tolerance",1e-8)
    set_attribute(model,"mip_rel_gap",1e-7)
    @variable(model,-1<=q[1:n]<=1)
    u=tvvars(model,q)
    @variable(model,z)
    @constraint(model,[j=-k:k],z<=sum(q[t]*r[t+k+j] for t=1:n))
    @objective(model,Max,z-h.fee*sum(u))
    @variable(model,E[js,0:n])
    for j in js
        fix(E[j,0],0.)
        for t=1:n
            @constraint(model,E[j,t]==E[j,t-1]+r[t+k+j]*q[t]-h.fee*u[t]-(t==n ? h.fee*u[n+1] : 0.))
        end
    end
    used=Set{Tuple{Int,Int}}()
    lo=0.
    best=zeros(n)
    hi=sum(abs,r[k+1:end-k])
    sec=0.
    status="NOT_STARTED"
    for iteration=1:300
        sec>=seconds && break
        set_time_limit_sec(model,max(.05,seconds-sec))
        optimize!(model)
        sec+=solve_time(model)
        state=termination_status(model)
        if !(state in (JuMP.MOI.OPTIMAL,JuMP.MOI.TIME_LIMIT))
            println("Rejected subproblem ",state," ",iteration)
            set_attribute(model,"presolve","off")
            if method!=:outer
                set_attribute(model,"solver","ipm")
            end
            optimize!(model)
            sec+=solve_time(model)
            state=termination_status(model)
            if !(state in (JuMP.MOI.OPTIMAL,JuMP.MOI.TIME_LIMIT))
                status=string(state,"_REJECTED")
                break
            end
        end
        status=string(state)
        if iteration==1 || method==:outer
            hi=min(hi,objective_bound(model))
        end
        has_values(model) || break
        x=clamp.(value.(q),-1.,1.)
        check=replay(r,k,x,h,js)
        if check.violation<=1e-7
            if check.lo>lo
                best=x
                lo=check.lo
            end
            break
        end
        cuts=Tuple{Int,Int,Int}[]
        for j in js
            path=check.reports[j+k+1].E
            for s=0:n-width
                d=[path[s+t+1]-path[s+1] for t=1:width]
                if maximum(d)< -1e-7 && !((j,s) in used)
                    chosen=method==:scaled ? argmax(d./sqrt.(1:width)) : argmax(d)
                    push!(cuts,(j,s,chosen))
                end
            end
        end
        if isempty(cuts)
            status*="_TOL"
            break
        end
        for (j,s,a) in cuts
            push!(used,(j,s))
            if method==:outer
                y=@variable(model,[1:width],binary=true)
                @constraint(model,sum(y)==1)
                for t=1:width
                    M=sum(abs,view(r,s+1+k+j:s+t+k+j))+h.fee*(2t+1)
                    @constraint(model,E[j,s+t]-E[j,s]>=-M*(1-y[t]))
                end
            else
                @constraint(model,E[j,s+a]>=E[j,s])
            end
        end
        status*="_PARTIAL"
    end
    check=replay(r,k,best,h,js)
    @assert check.violation<=1e-7 && abs(check.lo-lo)<1e-7 && lo<=hi+1e-6
    (;status,lo,hi,gap=hi-lo,sec,violation=check.violation,cuts=length(used),best)
end
function improve()
    file=joinpath(dest,"E015.csv")
    rows=isfile(file) ? readlines(file) : ["id,scope,method,substatus,lo,hi,gap,sec,violation,cuts"]
    for method in (:closest,:scaled,:outer)
        for g in 1:5, i in (1,13), scope in ("original","all")
            now()<deadline || return
            a=d009(g,i)
            key="$(a.id),$scope,$method,"
            any(startswith(key),rows) && continue
            h=Rules(underwater=10)
            js=scope=="all" ? collect(-3:3) : [0]
            b=recover(a.r[8:265],3,h,js,method)
            atomic(io->write(io,b.best),joinpath(dest,"E015-$(a.id)-$scope-$method.bin"))
            push!(rows,key*join((b.status,b.lo,b.hi,b.gap,b.sec,b.violation,b.cuts),','))
            savepoint(file,rows)
            println(now()," ",last(rows))
            flush(stdout)
        end
    end
end
improve()
