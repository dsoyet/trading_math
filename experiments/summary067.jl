include("phase3.jl")
include("read3.jl")
include("../src/fifoaudit.jl")
function summary67()
    old=rows3("../phase2/E044-paired.csv")
    rows=reduce(vcat,[rows3("E067-$g-1.0.csv") for g=1:4])
    @assert length(rows)==length(unique(t->(t.e,t.i,t.H),rows))==115
    for t in rows
        z=only(filter(u->u.e==t.e && u.i==t.i && u.H==t.H,old))
        @assert z.lo==t.old<t.lo && t.target==.99z.Vhi && t.upper==z.upper
        q=parse.(Int,split(t.q,':'))
        n=t.e==39 ? 4096 : 2048
        @assert length(q)==n
        x=randn(Xoshiro((t.e==39 ? 2110000 : 2210000)+t.i),n+2)
        a=exact67(x,q,t.e==39 ? (0:0) : (-1:1),t.H)
        @assert isempty(a.bad) && a.ok && t.lo==a.v/a.den
    end
    for (key,g) in groups3(t->(t.e,t.H),rows)
        println(key," ",count(t->t.lo>=t.target,g),"/",length(g)," ",minimum(abs(t.lo-t.target) for t in g))
    end
end
summary67()
