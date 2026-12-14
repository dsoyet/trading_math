using Random, Test
include("../src/fifoaudit.jl")
@testset "FIFO retained costs D012" begin
    for i=1:32
        r=rand(Xoshiro(1210000+i),[-4,-3,-2,-1,1,2,3,4],9)[2:8]
        for id=0:5^7-1
            q=ntuple(t->id÷5^(t-1)%5-2,7)
            @test fifoqueue(r,q)==fifosuffix(r,q)
        end
    end
end
