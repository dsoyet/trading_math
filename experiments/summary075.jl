include("phase3.jl")
include("read3.jl")
function summary75()
    ref=rows3("summary061.csv")
    rows=rows3("E075.csv")
    @assert length(rows)==768
    stats=NamedTuple[]
    for ((group,rho,c,beta),g) in groups3(t->(1+(t.i>32),t.rho,t.c,t.beta),rows)
        y=only(z for z in ref if z.group==group && z.rho==rho && z.c==c && z.h==1/beta)
        avg(p)=mean(getproperty(t,p) for t in g)
        @assert length(g)==32 && all(t->t.chi>=2t.A>=0 && t.thermal>0,g)
        push!(stats,(;group,rho,c,beta,A=avg(:A),thermal=avg(:thermal),chi=avg(:chi),shift=y.chi,long=sum(t.long for t in g)))
    end
    write3("summary075.csv",stats)
end
summary75()
