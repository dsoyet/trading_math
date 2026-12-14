include("phase3.jl")
include("../src/solve.jl")
BLAS.set_num_threads(1)
function run49(g)
    @assert 1<=g<=8
    path=joinpath(phase3,"E049-$g.csv")
    for i=g:8:512
        seed=2710000+i
        x=randn(Xoshiro(seed),8200)
        for b in (128,1024,8192), K in (1,2,4)
            now()<limit3 || return
            seen3(path,"$i,$b,$K") && continue
            r=x[5-K:4+b+K]
            m=2K+1
            a=robust(r,K)
            y=[sum(@view r[t:t+m-1])/m for t=1:b]
            U=sum(abs,y)
            p=spectrum(r,sign.(y))
            L=minimum(p)
            trace=sum(abs2,p.-U)/b
            pred=trace/(2sqrt(2m/pi))
            q0=[sign(sum(r[t+j-1]*a.λ[j] for j=1:m)) for t=1:b]
            corrections=join(("$t:"*string(a.q[t]) for t=1:b if a.q[t]!=q0[t]),'|')
            w=join(a.λ,':')
            checkpoint3(path,(;i,b,K,seed,sha=hash3(r),U,L,trace,pred,a.v,a.lower,a.upper,a.err,a.violation,a.seconds,a.status,w,corrections))
        end
    end
end
run49(parse(Int,only(ARGS)))
