include("E141.jl")
function run144(i)
    path=joinpath(phase3,"E144-$i.csv")
    seen3(path,"$i,0.25") && return
    now()+Minute(6)<limit3 || return
    src=only(t for t in rows3("E143.csv") if t.i==i && t.pass=="unresolved")
    x=randn(Xoshiro(2110000+i),4098)
    ans=search141(i,src,x;extended=true,slack=1e-5,pool=true)
    z=witness139(i,src,x,ans)
    checkpoint3(path,z)
    println((i,z.lo-z.old,z.target-z.lo,z.pass,z.trace))
end
abspath(PROGRAM_FILE)==(@__FILE__) && run144(parse(Int,only(ARGS)))
