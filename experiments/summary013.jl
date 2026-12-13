include("tables.jl")
val(x)=x=="NA" ? -Inf : x
function main()
    rows=table("E013.csv")
    @assert length(rows)==1664
    stats=map(grouped(x->(x.i<=16 ? "explore" : "repeat",x.variant,x.rule),rows)) do ((sample,variant,rule),rs)
        @assert all(x->x.V==max(val(x.no),val(x.yes),val(x.undefined)),rs)
        feasible=filter(x->x.yes!="NA",rs)
        rel=filter(x->x.V>0,feasible)
        (;sample,variant,rule,N=length(rs),can=length(feasible),yes=count(x->x.V==x.yes,rs),
          no=count(x->x.V==x.no,rs),undef=count(x->x.V==x.undefined,rs),
          must=count(x->max(val(x.no),val(x.undefined))<x.V,rs),
          must99=count(x->x.V>0 && 100max(val(x.no),val(x.undefined))<99x.V,rs),
          must90=count(x->x.V>0 && 10max(val(x.no),val(x.undefined))<9x.V,rs),
          meanloss=avg([(x.V-x.yes)/8 for x in feasible]),
          relN=length(rel),meanrelative=avg([1-x.yes/x.V for x in rel]))
    end
    writetable("E013-groups.csv",stats)
    for (variant,rs) in grouped(x->x.variant,filter(x->x.rule=="P001",rows))
        println(variant," zero ",count(x->x.V==0,rs)," multiple ",count(x->x.count>1,rs))
    end
    for label in ("P003","P012","P011")
        for variant in ("original","shift","dd","hold")
            hits=filter(x->x.rule==label && x.variant==variant && x.V>val(x.yes),rows)
            if !isempty(hits)
                z=first(hits)
                println(label," ",variant," ",(z.i,z.path,z.V,z.yes,z.count))
            end
        end
    end
end
main()
