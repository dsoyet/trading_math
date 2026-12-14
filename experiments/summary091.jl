include("summary089.jl")
function summary91()
    old=filter(t->t.pass=="unresolved",rows3("E089-summary.csv"))
    raw=reduce(vcat,[rows3("E091-$j.csv") for j=1:4])
    @assert length(raw)==length(old)==23
    for p in old
        r=only(filter(t->t.i==p.i,raw))
        @assert r.H==p.H==.25 && r.target==p.target && p.upper==r.upper && r.old==p.lo
        check89(r)
    end
    println("improved ",count(t->t.lo>t.old,raw)," new certified ",count(t->t.pass=="certified",raw))
    println(sort([(t.i,round(t.target-t.lo;digits=4)) for t in raw if t.pass=="unresolved"]))
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary91()
