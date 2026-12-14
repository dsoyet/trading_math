include("phase3.jl")
include("read3.jl")
fraction119(x)=//(parse.(Int,split(x,"//"))...)
function summary119()
    z=rows3("E119.csv")
    @assert length(z)==512
    a=[(;r.i,r.side,r.kind,r.pct,r.whole,u=fraction119(r.scaled),
        c=fraction119(r.coarse),d=fraction119(r.regular),v=fraction119(r.full)) for r in z]
    rows=NamedTuple[]
    for ((kind,pct),b) in groups3(r->(r.kind,r.pct),a)
        stats=(;kind,pct,whole=count(x->x.whole>0,b),scaled=count(x->x.u>0,b),
            grow=count(x->x.u>x.whole,b),second=count(x->x.v>x.u,b),
            coarse=count(x->x.v>x.c,b),miss=count(x->20x.c<19x.v,b),isolated=count(x->x.v>x.d,b),
            gap=maximum(x.v-x.d for x in b))
        push!(rows,stats)
        println(stats)
    end
    println(filter(x->x.v>x.d,a))
    write3("summary119.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && summary119()
