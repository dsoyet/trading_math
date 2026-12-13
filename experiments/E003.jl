include("../src/data.jl")
include("../src/solve.jl")
function bench()
    r=sample("D001-001")
    path=joinpath(out,"E003.csv")
    header="n,K,method,status,value,solver_s,total_s,julia_alloc_bytes,process_peak_bytes,err,violation,pairgap"
    lines=isfile(path) ? readlines(path) : [header]
    for method in (:primal,:dual)
        robust(window(r,100,1),1,method)
    end
    for (n,ks) in [(100,[0,1,2,5,10,20,50,100,200,500,1000]),(1000,[0,1,5,20,50]),(10000,[0,1,2,5])]
        for k in ks
            any(startswith("$n,$k,"),lines) && continue
            x=window(r,n,k)
            pair=map((:primal,:dual)) do method
                GC.gc()
                t=@timed robust(x,k,method)
                a=t.value
                println(n," ",k," ",method," ",t.time)
                flush(stdout)
                (a.v,join((n,k,method,a.status,a.v,a.seconds,t.time,t.bytes,Sys.maxrss(),a.err,a.violation),','))
            end
            gap=abs(pair[1][1]-pair[2][1])
            @assert gap<1e-7*max(1.,pair[1][1])
            append!(lines,[s*",$gap" for (_,s) in pair])
            atomic(io->foreach(s->println(io,s),lines),path)
        end
    end
end
bench()
