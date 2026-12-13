include("../src/data.jl")
include("../src/solve.jl")
function gaussian()
    path=joinpath(out,"E004.csv")
    lines=isfile(path) ? readlines(path) : ["id,n,K,status,ratio,target,bias,uniform_upper_ratio,err"]
    for i=1:30
        id="D001-"*lpad(i,3,'0')
        r=sample(id)
        for n in (100,1000,10000), k in (1,2,5)
            n==10000 && i>10 && continue
            any(startswith("$id,$n,$k,"),lines) && continue
            x=window(r,n,k)
            a=robust(x,k,:primal)
            v0=analytic(window(r,n,0)).v
            ratio=a.v/v0
            target=1/sqrt(2k+1)
            ub=sum(abs(sum(view(x,t:t+2k))) for t=1:n)/(2k+1)/v0
            @assert ratio<=ub+1e-8
            push!(lines,join((id,n,k,a.status,ratio,target,ratio-target,ub,a.err),','))
            atomic(io->foreach(s->println(io,s),lines),path)
        end
        println(i)
        flush(stdout)
    end
end
gaussian()
