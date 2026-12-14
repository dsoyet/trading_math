using Dates
include("../src/data.jl")
const phase3=joinpath(out,"phase3")
const limit3=DateTime(9999,12,31)
function d023(i,rho,n)
    @assert 1<=i<=24 && abs(rho)==.6 && 1<=n<=6144
    x=randn(Xoshiro(2310000+i),6146)
    for j=2:length(x)
        x[j]=.6*x[j-1]+.8*x[j]
    end
    if rho<0
        x[2:2:end].*=-1
    end
    x[1:n+2]
end
function checkpoint3(path,row)
    ls=isfile(path) ? readlines(path) : [join(keys(row),',')]
    @assert first(ls)==join(keys(row),',')
    push!(ls,join(values(row),','))
    atomic(io->foreach(s->println(io,s),ls),path)
end
seen3(path,key)=isfile(path) && any(startswith(key*","),readlines(path))
hash3(x)=bytes2hex(sha256(reinterpret(UInt8,x)))
