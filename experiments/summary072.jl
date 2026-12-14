include("phase3.jl")
include("read3.jl")
function summary72()
    data=rows3("E072.csv")
    @assert length(data)==length(unique(t->(t.i,t.N,t.b,t.rho),data))==3840
    rows=NamedTuple[]
    for ((batch,N,gamma,rho),g) in groups3(t->(1+(t.i>64),t.N,t.gamma,t.rho),data)
        @assert length(g)==64
        t=first(g)
        hits=mean(z.hits/128 for z in g)
        cover=t.risk==0 ? missing : mean(z.cover/128 for z in g)
        @assert all(z->0<=z.hits<=128 && -1<=z.cover<=128 && z.variance>=0,g)
        push!(rows,(;batch,N,gamma,rho,t.plus,t.minus,t.meanloss,t.risk,loss=mean(z.actual for z in g),
            zeroed=mean(z.zeroed for z in g),variance=mean(z.variance for z in g),initial=mean(z.initial for z in g),hits,cover,fallback=sum(z.fallback for z in g)))
    end
    write3("summary072.csv",rows)
end
summary72()
