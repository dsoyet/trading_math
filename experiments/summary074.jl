include("phase3.jl")
include("read3.jl")
function summary74()
    rows=rows3("E074.csv")
    @assert length(rows)==1152
    for ((c,p,b),g) in groups3(t->(t.c,t.p,t.b),rows)
        neg=filter(t->t.side<0,g)
        pos=filter(t->t.side>0,g)
        @assert length(neg)==length(pos)==32
        if c==0
            for t in neg
                u=only(z for z in rows if z.side==1 && z.c==c && z.i==t.i && z.b==b && abs(t.p+z.p-1)<1e-12)
                @assert t.flips+u.flips==255 && abs(t.hi/u.hi-1)<1e-11 && abs(t.lo/u.lo-1)<1e-11
            end
        end
        println((c,p,b)," ",count(i->pos[i].lo>neg[i].hi,1:32)," ",count(i->pos[i].hi<neg[i].lo,1:32)," ",round(mean(log(t.hi/t.lo)/256 for t in g);digits=6))
    end
end
summary74()
