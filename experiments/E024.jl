include("tables.jl")
using Dates
function sweep(x,q,k)
    z=floor.(q)
    n=length(q)
    scores=[dot(z,view(x,j:j+n-1)) for j=1:2k+1]
    changes=sort([(z[i]+1-q[i],i) for i in eachindex(q) if z[i]!=q[i]])
    best=minimum(scores)
    bestidx=0
    blocks=0
    for (j,(u,i)) in enumerate(changes)
        blocks+=(i==1 || q[i]!=q[i-1])
        for a=1:2k+1
            scores[a]+=x[i+a-1]
        end
        j<length(changes) && u==changes[j+1][1] && continue
        if minimum(scores)>best
            best=minimum(scores)
            bestidx=j
        end
    end
    for j=1:bestidx
        z[changes[j][2]]+=1
    end
    lo=minimum(sum(z[i]*x[i+j-1] for i=1:n) for j=1:2k+1)
    @assert abs(lo-best)<1e-6 && all(a->a in (-1,0,1),z)
    (;lo=max(lo,0.),bestidx,blocks,err=abs(lo-best))
end
function main()
    p=joinpath(phase,"E024.csv")
    rows=isfile(p) ? readlines(p) : ["id,K,blocks,status,lower,upper,relative_gap,seconds,err,steps"]
    for d in (1,3,4)
        source=table("E005/D00$d.csv")
        for i=1:100
            now()<DateTime(2026,12,14,4) || return
            id="D00$d-"*lpad(i,3,'0')
            any(startswith("$id,"),rows) && continue
            v=window(sample(id),10000,20)
            n=length(v)-40
            for k in (1,3,10,20)
                s=only(filter(y->y.id==id && y.K==k,source))
                q=open(io->read!(io,zeros(n)),joinpath(phase,"E005","$id-$k.bin"))
                x=v[21-k:end-20+k]./s.scale
                z=@timed sweep(x,q,k)
                a=z.value
                @assert a.lo<=s.upper+1e-6 && s.upper>0
                @assert s.lower-a.lo<=2k*a.blocks*maximum(abs,x)+1e-6
                push!(rows,join((id,k,a.blocks,"FEASIBLE_BOUND",a.lo,s.upper,max(0,1-a.lo/s.upper),z.time,a.err,a.bestidx),','))
            end
            atomic(io->foreach(s->println(io,s),rows),p)
        end
    end
    for ((kind,k),rs) in grouped(x->("Gaussian",x.K),table("E024.csv"))
        v=[x.relative_gap for x in rs]
        println(kind," ",k," median max within1% ",(median(v),maximum(v),count(<=(.01),v)))
    end
end
main()
