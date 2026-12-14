include("summary052.jl")
include("../src/solve.jl")
include("../src/cost.jl")
function audit55(z)
    x=randn(Xoshiro(z.seed),6146)
    @assert z.seed==3310000+z.i
    for t=2:length(x)
        x[t]=.9x[t-1]+sqrt(1-.9^2)*x[t]
    end
    x=x[1:z.n+2]
    c=sqrt(.1)
    W=pathdp((x[1:z.n]+x[3:end])/2,c)
    @assert abs(W.v-z.U)<1e-7
    audit52(z;x,c,base=W.q)
end
function summary55()
    rows=audit55.(vcat([rows3("E055-$g.csv") for g=1:8]...))
    @assert length(rows)==length(Set((r.i,r.n,r.kind) for r in rows))==1024
    results=NamedTuple[]
    for ((batch,n),rs) in groups3(r->(r.batch,r.n),rows)
        loss(k)=sort(filter(r->r.kind==k,rs);by=r->r.i)
        fixed,unit,observe,execute=loss.(("fixed","unit","observe","execute"))
        @assert length(fixed)==length(unit)==length(observe)==length(execute)==32
        v(a)=[r.loss for r in a]
        se(x)=std(x)/sqrt(32)
        jump=v(observe)-v(unit)
        adjacent=v(unit)-v(fixed)
        @assert minimum(jump)>-1e-6 && minimum(adjacent)>-1e-6
        push!(results,(;batch,n,common=mean(v(fixed)),unit=mean(v(unit)),observe=mean(v(observe)),execute=mean(v(execute)),
            jump=mean(jump),se=se(jump),adjacent=mean(adjacent),adjSE=se(adjacent),err=maximum(r->r.err,rs)))
    end
    results
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("summary055.csv",summary55())
