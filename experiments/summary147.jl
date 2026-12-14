include("summary091.jl")
function summary147()
    for (e,ids) in ((144,(18,23)),(146,(18,23)),(147,1:3),(148,1:3)), id in ids
        i=e>=147 ? 18 : id
        z=only(rows3("E$e-$id.csv"))
        p=only(r for r in rows3((e==148 || e==147 && id==1) ? "E146-18.csv" : "E143.csv") if r.i==i)
        @assert z.i==i && p.pass=="unresolved" && z.H==p.H==.25 && z.old==p.lo && z.upper==p.upper && z.target==p.target
        check89(z)
        println((e,id,z.pass,z.lo-z.target))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary147()
