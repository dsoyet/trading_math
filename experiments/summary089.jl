include("E070.jl")
function check89(r)
    x=randn(Xoshiro(2110000+r.i),4098)
    q=parse.(Int,split(r.q,':'))
    z=exact67(x,q,0:0,r.H)
    @assert z.ok && isempty(z.bad) && z.v/z.den==r.lo && r.old<=r.lo<=r.upper
    if r.pass=="certified"
        p=proof70(x,q,0:0,r.H,r.weight,r.lines)
        @assert p.pass && p.lo==r.lo
    else
        @assert r.pass=="unresolved"
    end
end
function summary89(;partial=false)
    records=NamedTuple[]
    next=rows3("E089.csv")
    ok=tried=0
    for g=1:4
        prior=rows3("E067-$g-1.0.csv")
        for r in rows3("E088-$g.csv")
            p=only(filter(t->t.e==39 && t.i==r.i && t.H==r.H,prior))
            @assert p.lo==r.old && p.upper==r.upper && p.target==r.target
            check89(r)
            ans=r
            if r.pass=="unresolved"
                u=filter(t->t.i==r.i && t.H==r.H,next)
                partial && isempty(u) && continue
                ans=only(u)
                @assert ans.old==r.lo && ans.upper==r.upper && ans.target==r.target
                check89(ans)
                tried+=1
            else
                ok+=1
            end
            push!(records,(;i=r.i,H=r.H,E067=p.lo,E088=r.lo,lo=ans.lo,upper=r.upper,
                    target=r.target,pass=ans.pass))
        end
    end
    println((verified=length(records),first=ok,second=tried,all=count(z->z.pass=="certified",records)))
    if !partial
        @assert tried==length(next) && length(records)==33
        @assert Set((t.i,t.H) for t in records)==Set([(27,.5);[(i,.25) for i=1:32]])
        write3("E089-summary.csv",sort(records;by=z->(z.H,z.i)))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary89(;partial=!isempty(ARGS))
