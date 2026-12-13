include("tables.jl")
using Dates
# Boundary a,b are 0-based. Prefix price p[h+1+a].
function single(r,h,kind)
    n=length(r)-2h
    p=[0.;cumsum(r)]
    val=0.
    witness=(0,0,0)
    for d in (-1,1)
        enter=Inf
        a0=0
        for b=h+1:n
            a=b-h-1
            cost=kind==:entry ? maximum(d*p[a+1+l] for l=0:2h) : d*p[a+h+1]
            if cost<enter
                a0=a
                enter=cost
            end
            sell=kind==:exit ? minimum(d*p[b+1+l] for l=0:2h) : d*p[b+h+1]
            if sell-enter>val
                witness=(a0,b,d)
                val=sell-enter
            end
        end
    end
    a,b,d=witness
    lo=d==0 ? 0. : minimum(d*sum(view(r,a+1+h+(kind==:entry ? j : 0):b+h+(kind==:exit ? j : 0))) for j=-h:h)
    @assert abs(lo-val)<1e-7*max(1,val)
    (;val,witness,lo)
end
function check()
    rng=Xoshiro(161616)
    for n=4:12, h=1:3, trial=1:10
        x=rand(rng,-5:5,n+2h)
        for kind in (:entry,:exit,:base)
            best=0
            for a=0:n-h-1,b=a+h+1:n,d in (-1,1)
                worst=minimum(d*sum(x[a+h+1+(kind==:entry ? j : 0):b+h+(kind==:exit ? j : 0)]) for j=-h:h)
                best=max(best,worst)
            end
            @assert best==single(x,h,kind).val
        end
    end
end
function main()
    check()
    file=joinpath(phase,"E016.csv")
    rows=isfile(file) ? readlines(file) : ["id,h,n,base,entry,exit,entryloss,exitloss,delta,status,sec,error,entry_a,entry_b,entry_d,exit_a,exit_b,exit_d"]
    for d=1:6,i=1:100
        now()<DateTime(2026,12,14,4) || return
        id="D00$d-"*lpad(i,3,'0')
        any(startswith("$id,"),rows) && continue
        v=window(sample(id),10000,10)
        for h in (1,3,10)
            r=v[11-h:end-10+h]
            t=@timed (single(r,h,:base),single(r,h,:entry),single(r,h,:exit))
            b,e,f=t.value
            @assert b.val>0 && b.val+1e-7>=max(e.val,f.val)
            @assert abs(single(reverse(r),h,:entry).val-f.val)<1e-7*max(1,b.val)
            err=maximum(abs(z.val-z.lo) for z in t.value)
            push!(rows,join((id,h,length(v)-20,b.val,e.val,f.val,1-e.val/b.val,1-f.val/b.val,(f.val-e.val)/b.val,
                "EXACT_SCAN",t.time,err,e.witness...,f.witness...),','))
        end
        atomic(io->foreach(s->println(io,s),rows),file)
    end
end
main()
