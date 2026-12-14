include("E090.jl")
function blocks90(i,h;verify=false)
    x,w=input90(i)
    file="E090b-$i-$h.csv"
    path=joinpath(phase3,file)
    if !verify
        for k=1:32
            start=128(k-1)+1
            seen3(path,"$k") && continue
            now()+Minute(3)<limit3 || return
            z=solve90(x[start:start+129],.25,h,w;openstart=k>1)
            checkpoint3(path,(;k,status=z.status,seconds=z.sec,upper=Float64(z.upper),dual=join(z.mult,':')))
        end
    end
    rr=rows3(file)
    @assert [r.k for r in rr]==1:32
    total=big(0)//1
    for r in rr
        start=128(r.k-1)+1
        net=model90(x[start:start+129],.25,h,w;openstart=r.k>1)
        u=upper90(net,parse.(Int,split(r.dual,':')))
        @assert Float64(u)==r.upper
        total+=u
    end
    println((i,h,Float64(total),sum(z->z.seconds,rr)))
end
abspath(PROGRAM_FILE)==(@__FILE__) && blocks90(parse(Int,ARGS[1]),parse(Int,ARGS[2]))
