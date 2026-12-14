using Test
@testset "overlapping risk intervals" begin
    r=[20,20,20,5//2,-15//2,-5//2,100,-9,100,20,20]./10
    q=[1,1,1,-1,1//25,1,43//1000,1,1]
    v=r[2:10]
    for j=-1:1
        y=r[2+j:10+j].*q
        @test y[1]>1
        @test minimum(sum(y[i:end]) for i=1:9)>0
        for i=1:9,t=i:9
            z=sum(y[i:t])
            @test z>=-1
            @test (z==-1)==((j,i,t) in ((1,3,6),(-1,4,8)))
        end
    end
    g=copy(v)
    g[3:6].+=127//4000 .*r[5:8]
    g[4:8].+=9//100 .*r[4:8]
    @test findall(iszero,g)==[5,7]
    @test all(g[t]*q[t]>0 for t in (1,2,3,4,6,8,9))
    @test sum(v.*q)==sum(abs,g)+127//4000+9//100
end
