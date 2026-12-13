include("human_common.jl")
include("../src/ddcert.jl")
function pricecuts(x,J,H)
    n=length(x)-2
    res=Tuple{Vector{Tuple{Int,Float64}},Float64}[]
    invU(t,d)=max(1.,maximum(-d*x[t+j+1]/H for j in J))
    for t=1:n-1
        d=-sign(x[t+1])
        a=invU(t,d)
        b=invU(t+1,d)
        a>b+1e-9 || continue
        beta=1-b/a
        cum=0.
        for i=t-1:-1:max(t-8,0)
            cum+=d*x[i+2]
            cum< -1e-9 || break
            terms=[(t+1,d*b),(t,d*(a-b))]
            i>0 && push!(terms,(i,-d*beta*invU(i,-d)))
            push!(res,(terms,i==0 ? 1. : 1+beta))
        end
    end
    res
end
function run43(g)
    file=joinpath(dest,"E043-$g.csv")
    lines=isfile(file) ? readlines(file) : ["e,i,H,cuts,status,relaxLo,relaxHi,gap,seconds,violation,upper,lowerCost"]
    for e in (39,40), row in readlines(joinpath(dest,"E0$e-$g.csv"))[2:end]
        f=split(row,',')
        i=parse(Int,f[1])
        n=parse(Int,f[4])
        H=parse(Float64,f[5])
        key="$e,$i,$H,"
        any(startswith(key),lines) && continue
        now()<deadline || return
        x=randn(Xoshiro(parse(Int,f[2])),n+2)
        @assert bytes2hex(sha256(reinterpret(UInt8,x)))==f[3]
        J=e==39 ? [0] : collect(-1:1)
        cuts=pricecuts(x,J,H)
        a=ddcheck(x,1,0.,J;amount=H,fee=0.,ipm=true,cuts)
        ub=min(a.hi,parse(Float64,f[17]))
        cost=max(0.,1-ub/parse(Float64,f[7]))
        @assert abs(a.hi-a.lo)<1e-5
        atomic(io->write(io,a.q),joinpath(dest,"E043-$e-$i-$H.bin"))
        push!(lines,key*join((length(cuts),a.status,a.lo,a.hi,a.hi-a.lo,a.sec,a.violation,ub,cost),','))
        savepoint(file,lines)
        println(now()," ",key," ",cost)
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run43(parse(Int,only(ARGS)))
