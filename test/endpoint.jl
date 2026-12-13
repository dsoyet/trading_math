using Test
include("../experiments/E033.jl")
# Integers in tenths; D=1/20 evaluated without floating point.
function exact15(r,entry)
    best=0
    for i=2:length(r)-2, j=i+1:length(r)-1, d in (-1,1)
        worst=typemax(Int)
        for s=-1:1
            eq=peak=250
            for t=i+(entry ? s : 0):j+(entry ? 0 : s)
                eq+=d*r[t]
                peak=max(peak,eq)
                20eq<19peak && (worst=-1)
            end
            worst=min(worst,eq-250)
        end
        best=max(best,worst)
    end
    best
end
@testset "C15 and reversal" begin
    for (r,expected) in (([40,40,-14,40,40],[0,26]),([40,-14,-14,14,-10,-14,-40,-14,-10,14,-14,-14,40],[78,74]))
        @test [exact15(r,k) for k in (true,false)]==expected
        s=scan33(r./10,1,0.)
        @test s.val[3,2:3]*10≈expected
        @test s.val[2,2]≈s.val[2,3] atol=1e-7
    end
end
