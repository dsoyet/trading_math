using Test
include("../experiments/E043.jl")
@testset "necessary cuts under FIFO" begin
    for g=1:6
        r=randn(Xoshiro(430000+g),8)
        J=g<=3 ? [0] : [-1,0,1]
        H=.45
        cuts=pricecuts(r,J,H)
        v=ddcheck(r,1,0.,J;amount=H,fee=0.,cuts)
        best=-Inf
        err=0.
        for p in Iterators.product(ntuple(_->-2:2,6)...)
            q=collect(p)./2
            absdraw(r,1,q,J,0.)<=H || continue
            lots=Float64[]
            prev=0
            legal=true
            for t=1:6
                p[t]*prev<=0 && empty!(lots)
                qty=abs(p[t])
                if qty>length(lots)
                    sum(lots)<0 && (legal=false)
                    append!(lots,zeros(qty-length(lots)))
                else
                    deleteat!(lots,1:length(lots)-qty)
                end
                lots.+=sign(p[t])*r[t+1]
                prev=p[t]
            end
            legal || continue
            for (terms,rhs) in cuts
                err=max(err,sum(b*q[i] for (i,b) in terms)-rhs)
            end
            best=max(best,minimum(spectrum(r,q)))
        end
        @test err<1e-8
        @test best<=v.hi+1e-7
        @test abs(v.hi-v.lo)<1e-7
    end
end
