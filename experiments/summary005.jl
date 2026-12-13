include("tables.jl")
function summarize005()
    raw=vcat([table("E005/D00$d.csv") for d=1:6]...)
    audit=table("E005/audit.csv")
    @assert length(raw)==length(audit)==3000
    par=split.(readlines(joinpath(data,"index.csv"))[2:end],',')
    idx(x)=parse(Int,x.id[6:end])
    model(x)=parse(Int,x.id[4:4])
    function group(x)
        d=model(x)
        a=par[100*(d-1)+idx(x)][3]
        (d,a,Int(x.K))
    end
    println("E005 max gap, raw violation, audit L, H ",(maximum(x.gap for x in raw),maximum(x.violation for x in raw),maximum(x.lower_error for x in audit),maximum(x.upper_error for x in audit)))
    metrics=[:capture,:holding,:net,:gross,:flat,:winrate,:payoff,:concentration,:flip,:winlength,:losslength,:Rpred,:Tpred,:signloss,:signL1,:lambdaL1]
    summary=map(grouped(group,raw)) do ((d,param,K),rs)
        (;d,param,K,N=length(rs),tvbar=mean(x.tv/x.n for x in rs),sd=std(x.capture for x in rs),
         payoffN=count(x->!ismissing(x.payoff),rs),(key=>avg([getproperty(x,key) for x in rs]) for key in metrics)...)
    end
    writetable("E005-groups.csv",summary)
end
summarize005()
