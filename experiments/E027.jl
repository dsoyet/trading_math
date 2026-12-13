include("human_common.jl")
include("../src/turnband.jl")
function main(g)
    file=joinpath(dest,"E027-$g.csv")
    hdr="id,seed,hash,K,alpha,metric,status,lower,upper,gap,margin,iter,relax,seconds,baseL,baseH,baseStatus,baseViolation,baseSeconds"
    rows=isfile(file) ? readlines(file) : [hdr]
    n=30000
    for i=g:4:12,k in (1,3)
        id="D016-"*lpad(i,2,'0')
        seed=1610000+i
        r=randn(Xoshiro(seed),n+6)
        hash=bytes2hex(sha256(reinterpret(UInt8,r)))
        x=r[4-k:end-3+k]
        a=robust(x,k)
        for alpha in (.999,.99,.95), metric in (-1,1)
            key="$id,$seed,$hash,$k,$alpha,$metric,"
            any(startswith(key),rows) && continue
            now()<deadline || return
            t=@timed column_band(x,k,a,alpha,metric)
            z=t.value
            push!(rows,key*join((z.status,z.lower,z.upper,z.gap,z.margin,z.iterations,z.relax,t.time,
                a.lower,a.upper,a.status,a.violation,a.seconds),','))
            atomic(io->write(io,z.q),joinpath(dest,"E027-$id-$k-$alpha-$metric.bin"))
            savepoint(file,rows)
            println(now()," ",id," ",k," ",alpha," ",metric," ",z.iterations," ",z.gap," ",t.time)
            flush(stdout)
        end
    end
end
main(parse(Int,only(ARGS)))
