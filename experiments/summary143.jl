include("summary091.jl")
function summary143()
    part(e,ids)=reduce(vcat,[rows3("E$e-$k.csv") for k in ids])
    old=filter(r->r.pass=="unresolved",part("091",1:4))
    @assert length(old)==18
    function compare(ref,trial)
        @assert length(trial)==length(ref)
        for z in trial
            t=only(r for r in ref if r.i==z.i)
            @assert t.pass=="unresolved" && z.H==t.H==.25 && z.old==t.lo && z.upper==t.upper && z.target==t.target
            check89(z)
        end
        filter(t->t.pass=="unresolved",trial)
    end
    preview=part(137,1:2)
    @assert sort([z.i for z in preview])==[2,5,9]
    compare(filter(t->t.i in (2,5,9),old),preview)
    history=[part(139,1:4),rows3("E140.csv"),part(141,1:4),part(142,(5,7,15,18,23)),rows3("E143.csv")]
    base=old
    for (j,a) in enumerate(history)
        base=compare(base,a)
        println((138+j,length(a),length(base)))
    end
    for z in old
        a=last(filter(t->t.i==z.i,vcat(history...)))
        println((a.i,a.pass,a.lo-a.target))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary143()
