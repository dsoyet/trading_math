using SHA, Random, Statistics, LinearAlgebra
const root=normpath(joinpath(@__DIR__,".."))
const data=joinpath(root,"datasets","V1")
const out=joinpath(root,"results")
digest(p)=bytes2hex(open(sha256,p))
function atomic(f,p)
    open(f,p*".tmp","w")
    mv(p*".tmp",p;force=true)
end
function sample(id)
    file=joinpath(data,id*".bin")
    row=only(filter(s->startswith(s,id*","),readlines(joinpath(data,"index.csv"))))
    digest(file)==last(split(row,',')) || error("checksum $id")
    open(file) do io
        p=read!(io,zeros(12001))
        r=read!(io,zeros(12000))
        @assert eof(io) && p==[0.;cumsum(r)]
        r
    end
end
function window(r,n,K)
    @assert 1<=n<=10000 && 0<=K<=1000
    r[1001-K:1000+n+K]
end
