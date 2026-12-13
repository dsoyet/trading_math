include("tables.jl")
using Dates
function stop32(r,n)
    one=two=full=acc=0.
    prev=0
    l=0
    for t=2:n
        d=sign(r[t-1]+r[t]+r[t+1])
        nxt=sign(r[t]+r[t+1]+r[t+2])
        if d!=prev
            acc=0.
            l=0
        end
        l+=1
        acc+=d*r[t]
        prev=d
        if nxt==d
            full=max(full,-acc)
            l==1 && (one=max(one,-acc))
            l==2 && (two=max(two,-acc))
        end
    end
    @assert full==max(one,two)
    q=sign.(r[1:n].+r[2:n+1].+r[3:n+2])
    @assert !any(iszero,q)
    starts=[1;findall(!iszero,diff(q)).+1;n+1]
    m=0.
    for j=1:length(starts)-1
        t=starts[j]
        b=starts[j+1]-1
        t==b && continue
        m=max(m,-q[t]*r[t+1])
        b>=t+2 && (m=max(m,-q[t]*(r[t+1]+r[t+2])))
    end
    @assert abs(m-full)<1e-9
    (;one,two,full,scaled=full/sqrt(2log(n)),ratio=full/sqrt(1.2log(n)))
end
function main32()
    rows=NamedTuple[]
    ref=[a for g=1:4 for a in table("E028-$g.csv") if a.K==1]
    for a in ref
        now()<DateTime(2026,12,14,4) || return
        path=joinpath(root,"datasets","D017",a.id*".bin")
        @assert digest(path)==a.hash
        x=read!(path,zeros(2^22+60000))
        for n in 2 .^ (10,14,18,22)
            u=@timed stop32(view(x,30000:30001+n),n)
            push!(rows,(;a.id,n,u.value...,seconds=u.time))
        end
    end
    writetable("E032.csv",rows)
    for (n,g) in grouped(r->r.n,rows)
        println((n,mean(r.ratio for r in g),count(r->r.one>=r.two,g),mean(r.full for r in g)))
    end
end
main32()
