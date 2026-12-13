using Test,Random,LinearAlgebra,Statistics
@testset "T5 and T25 covariance calculations" begin
    for k in (1,2,3,10,20),rho in (-.8,-.4,0.,.4,.8)
        m=2k+1
        w=fill(1-rho,m)
        w[1]=w[m]=1
        w./=sum(w)
        C=[rho^abs(i-j) for i=1:m,j=1:m]
        c=[rho^abs(i-j-1) for i=1:m,j=1:m]
        D=1+rho+2k*(1-rho)
        @test C*w≈fill((1+rho)/D,m)
        @test dot(w,c*w)/dot(w,C*w)≈1-(1-rho)/D
        if rho==0
            gam(v)=dot(v,c*v)/dot(v,v)
            f(v)=acos(gam(v))/π
            eps=1e-6
            grad=[(f(w+eps*C[:,j])-f(w-eps*C[:,j]))/(2eps) for j=1:m]
            @test sum(abs2,grad.-mean(grad))≈2m*(m-2)/(π^2*(2m-1)) rtol=1e-6
        end
    end
end
@testset "T26 cyclic identity" begin
    for n=1:7
        valid=true
        for steps in Iterators.product(ntuple(_->(-2,-1,0,1,3),n)...)
            h=sum(max(0,minimum(cumsum(circshift(collect(steps),j)))) for j=0:n-1)
            valid &= h==max(sum(steps),0)
        end
        @test valid
    end
end
@testset "T28 sign and variance via explicit projections" begin
    for k in (1,2,3,7,20), l in (1,2,3,k,k+1,2k,2k+1,3k,6k+2)
        m=2k+1
        ids=-k:l+k+1
        windows=Float64[abs(i-j)<=k for i in 0:l+1,j in ids]
        C=windows[[1,end],:]
        G=Float64[1<=j<=l for j in ids]
        residual=G-C'*((C*C')\(C*G))
        v=dot(residual,residual)
        @test v>=l/3-1e-10
        @test minimum(windows[2:end-1,:]*residual)>=-1e-9
        @test v≈l-2min(l,k)^2/(m+max(m-l-1,0))
    end
    f(t)=sign(t)*(.1min(.5,abs(t))+clamp(abs(t)-.5,0.,1.)-max(0.,abs(t)-1.5))
    for k in (50,100,300)
        m=2k+1
        S(i)=f((i+k)/m)-f((i-k-1)/m)
        @test minimum(S(i) for i=-floor(Int,1.4m):floor(Int,1.4m))>.09
        @test maximum(S(i) for i in (-round(Int,1.6m),round(Int,1.6m)))<-.15
        @test S(0)<.12
    end
end
