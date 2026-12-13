using Test
include("../src/data.jl")
include("../src/solve.jl")
include("../src/features.jl")

# Exact independent LP vertex enumeration: A*[q;z] <= b.
function vertex(r,k)
    n=length(r)-2k
    A=[vcat(-r[j:j+n-1],1) for j=1:2k+1]
    b=zeros(Int,length(A))
    for i=1:n, d in (-1,1)
        push!(A,[j==i ? d : 0 for j=1:n+1])
        push!(b,1)
    end
    M=Rational{BigInt}.(stack(A;dims=1))
    best=0//1
    for bits=1:2^length(b)-1
        count_ones(bits)==n+1 || continue
        ids=findall(i->isodd(bits>>(i-1)),eachindex(b))
        B=M[ids,:]
        iszero(det(B)) && continue
        x=B\Rational{BigInt}.(b[ids])
        all(M*x .<= b) && (best=max(best,x[end]))
    end
    Float64(best)
end
function verify()
    rows=["case,K,discrete,exact,primal,dual,gap,maxerr,status"]
    cases=[[2,-1,1,1],[0,0,0,0],[1,-1,1,-1],[1,2,3,4],
        [3,-2,0,1,-5,2,3],[-2,1,3,-1,2,2,0]]
    for (i,r) in enumerate(cases)
        pad=length(r)÷3
        n=length(r)-2pad
        prev=Inf
        for k=0:pad
            x=r[1+pad-k:end-pad+k]
            profits(q)=[sum(q[t]*r[pad+t+j] for t=1:n) for j=-k:k]
            @test all(iszero,profits(zeros(n)))
            disc=maximum(q->minimum(profits(q)),Iterators.product(ntuple(_->-1:1,n)...))
            exact=vertex(x,k)
            a,b=robust(x,k),robust(x,k,:dual)
            @test disc<=exact+1e-9 && exact<=prev+1e-9
            prev=exact
            for sol in (a,b)
                @test maximum(abs,sol.q)<=1
                @test sol.v≈exact atol=1e-8
                @test sol.profits≈profits(sol.q) atol=1e-8
                @test minimum(profits(sol.q))>=exact-1e-8
                @test sol.upper≈exact atol=1e-8
                if k==0
                    @test sol.v≈analytic(x).v atol=1e-8
                    @test all(abs.(sol.q[x.!=0]-sign.(x[x.!=0])).<1e-8)
                end
            end
            if i==1 && k==1
                @test disc==0 && exact==1/3
                @test a.q≈[2/3,1]
            end
            push!(rows,join((i,k,disc,exact,a.v,b.v,abs(a.v-b.v),max(a.err,b.err),a.status),','))
        end
    end
    atomic(io->foreach(s->println(io,s),rows),joinpath(out,"E002.csv"))
end
@testset "Trading Math" begin
    verify()
    f=features([2,2,3,1,-1],[1.,.5,-1.,1e-10,1.])
    @test f.lengths==[2,1,1] && f.gains==[3,-3,-1]
    @test f.holding==4/3 && f.flat==.2 && f.winrate==1/3 && f.payoff==1.5
    @test f.winning_duration==2 && f.losing_duration==1
    @test f.drawdown≈4 && f.turnover≈6
    @test ismissing(features(zeros(2),zeros(2)).capture)
    x=window(sample("D001-001"),10000,5)
    a=robust(x,5)
    z=features(x,a.q)
    @test z.optimal≈a.v && z.original≈a.profits[6]
    atomic(joinpath(out,"example.txt")) do io
        println(io,"D001-001 n=10000 K=5 primal ",a.status," V=",a.v)
        for key in keys(z)
            key in (:lengths,:gains) || println(io,key,"=",z[key])
        end
    end
    atomic(io->foreach(v->println(io,v),a.q),joinpath(out,"example_q.txt"))
end
