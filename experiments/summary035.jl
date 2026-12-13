include("tables.jl")
function main35()
    base=Dict((r.id,r.variant)=>r.lo for f in ("E012.csv","E012-retry.csv") for r in table(f) if r.status=="OPTIMAL")
    rows=NamedTuple[]
    for e in (29,35),d in ("D1","D2"),g=1:3
        bound=(d=="D1" ? (e==29 ? 1.5 : .75) : (e==29 ? 1.5 : 3.))
        Q=d=="D1" ? .5 : 1.
        for (id,pair) in grouped(r->r.id,filter(x->x.rule=="P012",table("E0$e-$g-$d.csv")))
            v=base[id,d]
            y=only(filter(r->r.yes==1,pair))
            z=only(filter(r->r.yes==0,pair))
            @assert all(r->r.status=="OPTIMAL" && r.gap<1e-6,pair) && abs(max(y.lo,z.lo)-v)<1e-6
            q=read!(joinpath(phase,"E0$e-$id-$d-P012-true.bin"),zeros(63))
            i=parse(Int,last(split(id,'-')))
            rho=(-.4,0.,.4)[g]
            x=randn(Xoshiro(1110000+100g+i),69)
            for j=2:69
                x[j]=rho*x[j-1]+sqrt(1-rho^2)*x[j]
            end
            r=x[4:66]./mean(abs,x[4:66])
            gain=0.
            hits=0
            for j=1:63
                (j==1 || q[j]*q[j-1]<=0) && (gain=0.)
                gain+=r[j]*q[j]
                if gain<=-bound
                    @assert j==63 || q[j]*q[j+1]<=0
                    hits+=j<63
                end
            end
            push!(rows,(;d,id,bound,perUnit=bound/Q,yes=y.lo/v,no=z.lo/v,hits))
        end
    end
    writetable("E035-paired.csv",rows)
    for (key,g) in grouped(r->(r.d,r.perUnit),rows)
        println((key,mean(1-r.yes for r in g),count(r->r.no<.99-1e-6,g),count(r->r.yes<.99-1e-6,g),
            count(r->r.hits>0,g),count(r->r.yes>1-1e-6 && r.hits>0,g)))
    end
end
main35()
