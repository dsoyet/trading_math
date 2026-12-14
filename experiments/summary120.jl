include("phase3.jl")
include("read3.jl")
function summary120()
    frac(s)=//(parse.(Int,split(s,"//"))...)
    z=rows3("E120.csv")
    @assert length(z)==512
    rows=NamedTuple[]
    for ((kind,pct),q) in groups3(r->(r.kind,r.pct),z)
        a=[(;c=frac(x.coarse),l=frac(x.L),d=frac(x.D),t=frac(x.T),v=frac(x.full)) for x in q]
        row=(;kind,pct,plans=sum(x.plans for x in q),falsepass=sum(x.falsepass for x in q),
            falsereject=sum(x.falsereject for x in q),gain=count(x->x.v>x.c,a),
            onlyL=count(x->x.l>x.c,a),onlyD=count(x->x.d>x.c,a),
            jointonly=count(x->x.v>max(x.d,x.l)==x.c,a),
            needboth=count(x->x.v>max(x.d,x.l),a),
            coarseMiss=count(x->20x.c<19x.v,a),Lmiss=count(x->20x.l<19x.v,a),
            Dmiss=count(x->20x.d<19x.v,a),Tmiss=count(x->20x.t<19x.v,a),Tshort=count(x->x.v>x.t,a))
        println(row)
        push!(rows,row)
    end
    write3("summary120.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && summary120()
