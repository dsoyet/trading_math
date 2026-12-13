include("human_common.jl")
function construct(x,k,h,earliest)
    n=length(x)-2k
    model=labmodel()
    set_attribute(model,"primal_feasibility_tolerance",1e-8)
    @variable(model,-1<=q[1:n]<=1)
    u=tvvars(model,q)
    @variable(model,z)
    @constraint(model,[j=-k:k],z<=sum(q[t]*x[t+k+j] for t=1:n))
    @objective(model,Max,z-h.fee*sum(u))
    if earliest==0
        for t=1:n-h.underwater
            fix(q[t],0.;force=true)
        end
    end
    sec=0.
    best=zeros(n)
    status="NOT_STARTED"
    used=Set{Tuple{Int,Int}}()
    for it=1:80
        optimize!(model)
        sec+=solve_time(model)
        status=string(termination_status(model))
        has_values(model) || break
        v=clamp.(value.(q),-1.,1.)
        chk=replay(x,k,v,h,-k:k)
        if chk.violation<1e-7 && chk.lo>=0
            best=v
            break
        end
        before=length(used)
        for j=-k:k
            e=chk.reports[j+k+1].E
            for s=0:n-11
                (j,s) in used && continue
                d=e[s+2:s+12].-e[s+1]
                if maximum(d)< -1e-7
                    @assert earliest>0
                    t=s+earliest-1+argmax(d[earliest:11])
                    @constraint(model,sum(x[l+k+j]*q[l]-h.fee*u[l] for l=s+1:t)>=(t==n ? h.fee*u[n+1] : 0.))
                    push!(used,(j,s))
                end
            end
        end
        if length(used)==before
            status*="_NO_NEW_CUT"
            break
        end
        status*="_PARTIAL"
    end
    b=replay(x,k,best,h,-k:k)
    @assert b.violation<=1e-7
    (;best,lo=b.lo,status,sec,violation=b.violation,cuts=length(used))
end
function main()
    file=joinpath(dest,"E019.csv")
    rows=isfile(file) ? readlines(file) : ["id,earliest,substatus,lower,upper,gap,violation,sec,cuts"]
    for g=1:5,i in (1,13)
        a=d009(g,i)
        x=a.r[8:265]
        h=Rules(underwater=10)
        hi=costlp(x,3,h.fee).hi
        for firstday in (0,1,4,8)
            key="$(a.id),$firstday,"
            any(startswith(key),rows) && continue
            now()<deadline || return
            b=construct(x,3,h,firstday)
            push!(rows,key*join((b.status,b.lo,hi,hi-b.lo,b.violation,b.sec,b.cuts),','))
            atomic(io->write(io,b.best),joinpath(dest,"E019-$(a.id)-$firstday.bin"))
            savepoint(file,rows)
        end
    end
end
main()
