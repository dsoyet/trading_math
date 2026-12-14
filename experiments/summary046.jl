include("phase3.jl")
include("read3.jl")
include("../src/tilt.jl")
function verify46(r,old)
    x=d023(r.i,r.rho,r.n)
    @assert hash3(x)==old.hash==r.hash && r.status=="OPTIMAL"
    y=reshape(x[1:r.n],r.h,:)
    A=hcat([vec(sum(reshape(x[1+j:r.n+j],r.h,:);dims=1)) for j=0:2]...)
    open(joinpath(phase3,r.file)) do io
        q=read!(io,zeros(size(A,1)))
        w=read!(io,zeros(3))
        @assert eof(io) && minimum(w)>=0 && abs(sum(w)-1)<1e-12 && maximum(abs,q)<=1
        @assert abs(minimum(A'*q)-r.lo)<1e-7 && abs(sum(abs,A*w)-r.hi)<1e-7
    end
    a,b=minmax(old.Vlo,old.Vhi)
    if r.method=="EMPTY"
        @assert r.hi<.9a-1e-7
    else
        z=prob3(A,.9a,.9b,(;lower=r.lo,upper=r.hi),r.law=="grid",r.n)
        @assert isapprox(z.rateLo,r.rateLo;atol=1e-6) && isapprox(z.rateHi,r.rateHi;atol=1e-6)
    end
end
function main46()
    BLAS.set_num_threads(1)
    old=Dict((r.i,r.rho,r.n)=>r for g=1:4 for r in rows3("E045-$g.csv") if r.alpha==.9)
    rows=vcat([rows3("E046-$g.csv") for g=1:4]...)
    @assert length(rows)==length(Set((r.i,r.rho,r.n,r.h,r.law) for r in rows))==576
    for r in rows
        verify46(r,old[(r.i,r.rho,r.n)])
    end
    stats=map(groups3(r->(r.n,r.rho,r.h,r.law),rows)) do ((n,rho,h,law),rs)
        @assert length(rs)==24
        both=filter(r->isfinite(r.rateHi),rs)
        (;n,rho,h,law,avgRetention=mean(r.retentionLo for r in rs),empty=count(r->r.method=="EMPTY",rs),
          reached=length(both),minRet=minimum(r.retentionLo for r in rs),maxRet=maximum(r.retentionHi for r in rs),
          lo=isempty(both) ? missing : mean(r.rateLo for r in both),
          hi=isempty(both) ? missing : mean(r.rateHi for r in both),err=maximum(r.err for r in rs))
    end
    write3("summary046.csv",stats)
    rs=rows3("E046-profit.csv")
    @assert sort([r.g for r in rs])==1:32
    prob=map(1:4) do i
        total(c)=sum(getproperty(r,Symbol(c,i)) for r in rs)
        N=sum(r.count for r in rs)
        p,m,b=total("p"),total("m"),total("b")
        @assert 0<=b<=min(p,m) && p+m-b<=N
        half=sqrt(2log(800)/N)
        (;h=cld(i,2),law=iseven(i) ? "grid" : "box",N,p,m,b,positive=p/N,negative=m/N,
          diff=(p-m)/N,lower=(p-m)/N-half,upper=(p-m)/N+half)
    end
    write3("summary046-profit.csv",prob)
    println("max error ",maximum(r.err for r in rows))
end
main46()
