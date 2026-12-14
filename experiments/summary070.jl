include("E070.jl")
function audit70()
    total=ok=0
    for g=1:4
        base=rows3("E067-$g-1.0.csv")
        for t in rows3("E070-$g.csv")
            (;e,i,H)=t
            z=only(filter(r->(r.e,r.i,r.H)==(e,i,H),base))
            q=parse.(Int,split(t.extra=="same" ? z.q : t.extra,':'))
            n=e==39 ? 4096 : 2048
            @assert length(q)==n
            x=randn(Xoshiro((e==39 ? 2110000 : 2210000)+i),n+2)
            a=proof70(x,q,e==39 ? (0:0) : (-1:1),H,t.weight,t.lines)
            @assert (a.lo,a.upper,string(a.pass))==(t.lo,t.upper,t.pass)
            total+=1
            ok+=a.pass
        end
    end
    @assert total==83 && ok==82
    println("Exact FIFO witnesses: ",ok," of ",total)
end
abspath(PROGRAM_FILE)==(@__FILE__) && audit70()
