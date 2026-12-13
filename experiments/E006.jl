include("../src/data.jl")
include("../src/solve.jl")
include("../src/features.jl")
include("../src/cost.jl")
include("../src/supplement.jl")
using Dates
const target=joinpath(out,"phase2")
function experiment(g)
    path=joinpath(target,"E006-$g.csv")
    near=joinpath(target,"E007-$g.csv")
    head="id,seed,rho,hash,scale,K,c,mode,status,lower,upper,gap,violation,seconds,tv,trades,holding,gross,net,winrate,payoff,dd"
    h2="id,K,c,alpha,mode,side,floor,status,lower,upper,gap,violation,seconds,margin"
    rows=isfile(path) ? readlines(path) : [head]
    ranges=isfile(near) ? readlines(near) : [h2]
    @assert first(rows)==head && first(ranges)==h2
    for i=1:24
        a=d009(g,i)
        for k in (0,1,3,10)
            x=a.r[11-k:262+k]
            prev=Inf
            for (mode,c) in ((:stop,0.),(:net,0.),(:net,.05),(:net,.25),(:net,1.))
                now()<DateTime(2026,12,14,4) || return
                key=join((a.id,a.seed,a.rho,a.hash,a.scale,k,c,mode),',')*","
                j=findfirst(startswith(key),rows)
                if isnothing(j)
                    z=costlp(x,k,c;mode)
                    f=features(x,z.q)
                    push!(rows,key*join((z.status,z.lo,z.hi,z.gap,z.violation,z.seconds,f.turnover,length(f.gains),f.holding,
                                    f.gross,f.directional,f.winrate,f.payoff,f.drawdown),','))
                    savepoint(path,rows)
                    j=length(rows)
                end
                mode==:stop && continue
                rec=split(rows[j],',')
                lo,hi=parse.(Float64,rec[10:11])
                tv=parse(Float64,rec[15])
                @assert tv<=prev+1e-6
                prev=tv
                (i in (1,2,13,14) && k in (1,3) && c in (.05,.25) && lo>1e-6) || continue
                for alpha in (.999,.99,.95,.90), metric in (:long,:short,:mintv), side in (:outer,:inner)
                    key2=join((a.id,k,c,alpha,metric,side),',')*","
                    any(startswith(key2),ranges) && continue
                    floorval=side==:outer ? alpha*lo : alpha*max(lo,hi)+1e-8
                    y=costlp(x,k,c;mode=metric,floorval)
                    margin=minimum(spectrum(x,y.q))-c*turn(y.q)-alpha*max(lo,hi)
                    side==:inner && (@assert margin>=0)
                    push!(ranges,key2*join((floorval,y.status,y.lo,y.hi,y.gap,y.violation,y.seconds,margin),','))
                    savepoint(near,ranges)
                end
            end
        end
        println(now()," ",a.id)
        flush(stdout)
    end
end
experiment(parse(Int,only(ARGS)))
