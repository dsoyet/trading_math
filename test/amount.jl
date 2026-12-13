using Test,Random
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/account.jl")
include("../src/ddcert.jl")
@testset "fixed currency drawdown via all pairs" begin
    for i=1:12
        r=randn(Xoshiro(i),10)
        H=.05i
        a=ddcheck(r,1,0.,-1:1;amount=H)
        m=labmodel()
        @variable(m,-1<=q[1:8]<=1)
        u=tvvars(m,q)
        @variable(m,z)
        for j=1:3
            events=[0.;vec(permutedims(hcat(-0.05 .*u[1:8],r[j:j+7].*q)));-.05*u[9]]
            eq=cumsum(events)
            @constraint(m,z<=eq[end])
            for s=1:length(eq),t=s+1:length(eq)
                @constraint(m,eq[t]>=eq[s]-H)
            end
        end
        @objective(m,Max,z)
        optimize!(m)
        @test is_solved_and_feasible(m)
        @test a.lo-1e-7<=objective_value(m)<=a.hi+1e-7
        @test a.hi-a.lo<1e-7
        @test absdraw(r,1,a.q,-1:1,.05)<=H+1e-8
    end
end
