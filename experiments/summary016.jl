include("tables.jl")
function main()
    r=table("E016.csv")
    s=table("E017.csv")
    @assert length(r)==1800 && length(s)==3000
    group(x)=x.id[1:4]
    rec=map(grouped(x->(group(x),Int(x.h)),r)) do ((d,h),rs)
        (;d,h,entryloss=mean(x.entryloss for x in rs),exitloss=mean(x.exitloss for x in rs),
         entryworse=count(x->x.delta>1e-9,rs),exitworse=count(x->x.delta< -1e-9,rs),
         maxerror=maximum(x.error for x in rs))
    end
    writetable("E016-groups.csv",rec)
    trade=map(grouped(x->(group(x),Int(x.K)),s)) do ((d,K),rs)
        (;d,K,N=length(rs),top=avg([x.top for x in rs]),top80=sum(skipmissing([x.top80 for x in rs])),
          topN=count(x->!ismissing(x.top),rs),longwin=count(x->isequal(x.cut,1.),rs),
          defined=count(x->!ismissing(x.cut),rs),enter=avg([x.entrytrend for x in rs]),hold=avg([x.holdtrend for x in rs]))
    end
    writetable("E017-groups.csv",trade)
    for (k,rs) in grouped(x->x.h,r)
        println(k," entry worse, exit worse ",count(x->x.delta>1e-9,rs)," ",count(x->x.delta< -1e-9,rs))
    end
    for x in trade
        (x.top80>0 || x.d=="D001") && println(x)
    end
end
main()
