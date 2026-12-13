include("tables.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/account.jl")
include("../src/supplement.jl")
function main()
    a=filter(x->x.variant=="underwater",table("E011.csv"))
    b=table("E015.csv")
    c=table("E019.csv")
    @assert (length(a),length(b),length(c))==(20,60,40)
    rows=NamedTuple[]
    for x in a
        g,i=parse.(Int,split(x.id,"-")[2:end])
        r=d009(g,i).r[8:265]
        shifts=x.scope=="all" ? (-3:3) : (0:0)
        z=costlp(r,3,.05)
        l=max(x.lo,0.)
        u=min(x.hi,z.hi)
        for t in filter(t->t.id==x.id && t.scope==x.scope,b)
            f="E015-$(x.id)-$(x.scope)-$(t.method).bin"
            q=open(io->read!(io,zeros(252)),joinpath(phase,f))
            y=replay(r,3,q,Rules(underwater=10),shifts)
            @assert y.violation<=1e-7 && abs(t.lo-y.lo)<1e-7
            l=max(l,t.lo)
            u=min(u,t.hi)
        end
        if x.scope=="all"
            for t in filter(t->t.id==x.id,c)
                f="E019-$(x.id)-$(Int(t.earliest)).bin"
                q=open(io->read!(io,zeros(252)),joinpath(phase,f))
                y=replay(r,3,q,Rules(underwater=10),shifts)
                @assert y.violation<=1e-7 && abs(t.lower-y.lo)<1e-7
                l=max(l,t.lower)
            end
        end
        @assert l<=u+1e-6
        push!(rows,(;id=x.id,scope=x.scope,originalLo=x.lo,originalHi=x.hi,lo=l,hi=u,
              gap=max(u-l,0.),base=z.lo,minloss=max(0,1-u/z.lo),maxloss=max(0,1-l/z.hi)))
    end
    writetable("E015-combined.csv",rows)
    for (scope,rs) in grouped(t->t.scope,rows)
        println(scope," avg loss interval, max gap, close count ",(mean(t.minloss for t in rs),mean(t.maxloss for t in rs),maximum(t.gap for t in rs),count(t->t.gap<=1e-6,rs)))
    end
end
main()
