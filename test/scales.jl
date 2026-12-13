using Test,Random,LinearAlgebra
include("../src/solve.jl")
include("../src/cost.jl")
@testset "clipped messages and two fixed neighbors" begin
    for i=1:40
        c=mod(i,5)*.17
        g=randn(Xoshiro(44000+i),8)
        g[1]=(-1)^i*(2c+1)
        g[8]=(-1)^(i÷2)*(2c+1)
        L=zeros(8); R=zeros(8)
        for j=2:8
            L[j]=clamp(L[j-1]+g[j-1],-c,c)
            R[9-j]=clamp(R[10-j]+g[10-j],-c,c)
        end
        y=sign.(g+L+R)
        a=pathdp(g,c)
        @test a.q==y
        @test a.v≈maximum(dot(p,g)-c*turn(collect(p)) for p in Iterators.product(ntuple(_->-1:1,8)...)) atol=1e-8
        z=L.+g.-clamp.(L.+g,-c,c)
        @test abs(sum(abs,z)-a.v)<=2c+1e-9
    end
end
@testset "AR endpoint decomposition and block construction" begin
    for rho in (-.8,0.,.8), m in (3,4,7,40)
        r=randn(Xoshiro(48000+m),m+1)
        w=fill(1-rho,m); w[1]=w[m]=1.
        @test dot(w,r[2:end])≈sum(r[2:end].-rho.*r[1:end-1])+rho*(r[1]+r[2])
        @test [rho^abs(i-j) for i=1:m,j=1:m]*w≈fill(1+rho,m)
    end
end
@testset "extreme prefix construction and bound" begin
    for k in (1,2,3,10,80)
        m=2k+1
        for l=1:k
            r=zeros(m+l+1)
            r[2:1+l].=1/(2m-3l)
            r[l+2:m+1].=2/(2m-3l)
            r[m+2:end].=1/(2m-3l)
            r[k+2:k+l+1].=-1/l
            @test sum(abs2,r)≈1/l+2/(2m-3l)
            @test sum(r[1:m])<0
            @test maximum(abs(sum(r[j:j+m-1])) for j=2:l+2)<1e-10
        end
        r=randn(Xoshiro(36000+k),5000+2k)
        d=[sign(sum(r[j:j+2k])) for j=1:5000]
        prev=len=0
        full=trunc=acc=0.
        for j=1:4999
            if prev!=d[j]
                acc=0.
                len=0
            end
            acc+=d[j]*r[j+k]
            len+=1
            if d[j]==d[j+1]
                full=max(full,-acc)
                len<m && (trunc=max(trunc,-acc))
            end
            prev=d[j]
        end
        @test full==trunc
    end
end
