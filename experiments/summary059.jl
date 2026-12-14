include("phase3.jl")
include("read3.jl")
function summary59()
    rows=rows3("E059.csv")
    @assert length(rows)==length(Set((r.batch,r.i,r.side,r.kind) for r in rows))==576
    out=NamedTuple[]
    for ((batch,kind),rs) in groups3(r->(r.batch,r.kind),rows)
        pairs=groups3(r->r.i,rs)
        @assert length(pairs)==(batch==2 ? 96 : 24)
        for metric in (:v,:pos,:h90,:h95,:h99,:h999,:exact,:abs1,:abs4,:entry,:exit)
            diffs=Float64[]
            for (_,p) in pairs
                a,b=sort(p;by=r->r.side)
                @assert a.side==-1 && b.side==1 && a.total==b.total
                @assert all(r->r.total>=r.pos>=r.h90>=r.h95>=r.h99>=r.h999>=r.exact>=0,p)
                if metric in (:h90,:h95,:h99,:h999,:exact)
                    min(a.v,b.v)>0 || continue
                end
                any(r->ismissing(r[metric]),p) && continue
                push!(diffs,(b[metric]-a[metric])/(metric==:v ? a.scale : 1))
            end
            push!(out,(;batch,kind,metric,pairs=length(diffs),plus=count(>(0),diffs),minus=count(<(0),diffs),
                avg=mean(diffs),se=std(diffs)/sqrt(length(diffs)),med=median(diffs)))
        end
    end
    out
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("summary059.csv",summary59())
