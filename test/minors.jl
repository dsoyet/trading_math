using Test
include("../experiments/E048.jl")
@testset "exact minors and singular hulls" begin
    rng=Xoshiro(48103)
    for k=1:5,rep=1:30
        x=rand(rng,-10000:10000,9)
        rows=sort(randperm(rng,5)[1:k])
        cols=sort(randperm(rng,5)[1:k])
        mask(a)=sum(1<<(i-1) for i in a)
        val=det([BigInt(x[i+j-1]) for i in rows,j in cols])
        @test minor48(x,mask(rows),mask(cols))==val
    end
    @test kernel48([0,0,0,0],2,3)[1]==:singular_zero
    @test kernel48([1,-1,1,-1],2,3)[1]==:singular_zero
    @test kernel48([2,-1,-1,2],2,3)[1]==:interior
    @test kernel48([2,-1,1,1],2,3)[1]==:positive
    @test kernel48([1,1,1,1,1],3,3)[1]==:positive
end
