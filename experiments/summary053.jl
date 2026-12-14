include("phase3.jl")
include("read3.jl")
const N=262144
function audit53(rows)
    out53=NamedTuple[]
    for ((i,rho),group) in groups3(z->(z.i,z.rho),rows)
        x=randn(Xoshiro(3110000+i),N+8)
        for t=2:length(x)
            x[t]=rho*x[t-1]+sqrt(1-rho^2)*x[t]
        end
        sha=hash3(x)
        for z in group
            (;k,a,c)=z
            @assert z.sha==sha && z.seed==3110000+i && c==a*sqrt(1-rho) && z.status=="DP" && z.elapsed>=0
            q=zeros(N)
            # Independent backward DP, explicit two accumulated cash levels.
            buy=sell=-c
            for t=N:-1:1
                r=(x[t+4-k]+x[t+4+k])/2
                buy,sell=max(buy,sell-2c)+r,max(sell,buy-2c)-r
                q[t]=buy-sell
            end
            q[1]=sign(q[1])
            for t=2:N
                q[t]=sign(q[t]+2c*q[t-1])
            end
            @assert hash3(q)==z.qsha
            profit=[sum(q[t]*x[t+4+j] for t=1:N) for j=-k:k]
            @assert maximum(abs,profit-parse.(Float64,split(z.cols,':')))<1e-6
            @assert z.tv==sum(abs(q[t]-q[t-1]) for t=2:N)+2
            err=max(abs(z.upper-z.lo),abs(z.lo-(max(buy,sell)-c)))
            @assert err<1e-5
            for j=0:k-1
                gap=(profit[k+1+j]+profit[k+1-j]-profit[1]-profit[end])/(2N*(1-rho))
                push!(out53,(;i,batch=i<=32 ? 1 : 2,rho,k,a,j,gap,err))
            end
        end
    end
    out53
end
function summary53()
    rows=vcat([rows3("E053-$g.csv") for g=1:8]...)
    @assert length(rows)==length(Set((z.i,z.rho,z.k,z.a) for z in rows))==3840
    out=NamedTuple[]
    for ((batch,rho,k,a,j),r) in groups3(z->(z.batch,z.rho,z.k,z.a,z.j),audit53(rows))
        @assert length(r)==32
        vals=[z.gap for z in r]
        push!(out,(;batch,rho,k,a,j,gap=mean(vals),se=std(vals)/sqrt(32),err=maximum(z->z.err,r)))
    end
    out
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("summary053.csv",summary53())
