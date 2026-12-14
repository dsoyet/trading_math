include("phase3.jl")
include("read3.jl")
function summary66()
    rows=rows3("E066.csv")
    props=rows3("E066-props.csv")
    @assert length(props)==64*3*2*9
    for ((batch,b),g) in groups3(t->(1+(t.i>16),t.bias),rows)
        x=filter(t->t.h==1000,g)
        pairs=groups3(t->(t.i,t.side),x)
        @assert length(pairs)==32
        for (_,w) in pairs
            @assert isodd(length(w)) && first(w).l=="0//1" && last(w).u=="1//1"
            for i=2:2:length(w)
                @assert w[i-1].l==w[i].l && w[i+1].u==w[i].u
                @assert w[i].mask&w[i-1].mask==w[i].mask && w[i].mask&w[i+1].mask==w[i].mask
            end
        end
        println((batch,b)," cuts, type disjoint, empty, both directions coexist ",
          (count(p->length(last(p))>3,pairs),count(p->first(last(p)).mask&last(last(p)).mask==0,pairs),
          count(p->last(last(p)).mask&1>0,pairs),count(p->any(t->t.mask&30>0 && t.mask&7680>0,last(p)),pairs)))
    end
    for ((b,t),g) in groups3(r->(r.bias,r.t),props)
        println((b,t)," yes necessary, unattainable, undefined possible, n")
        println([begin
            w=filter(r->r.a==a && r.v>0,g)
            (count(r->100max(r.no,r.na)<99r.v,w),count(r->100r.yes<99r.v,w),count(r->100r.na>=99r.v,w),length(w))
        end for a=1:9])
    end
end
summary66()
