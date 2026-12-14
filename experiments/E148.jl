include("E141.jl")
function run148(b)
    i=18
    path=joinpath(phase3,"E148-$b.csv")
    seen3(path,"$i,0.25") && return
    now()+Minute(6)<limit3 || return
    src=only(t for t in rows3("E146-18.csv") if t.i==i && t.pass=="unresolved")
    x=randn(Xoshiro(2110000+i),4098)
    ans=search141(i,src,x;extended=true,slack=1e-5,pool=true,keep=true,radius=(0,2,5)[b])
    z=witness139(i,src,x,ans)
    checkpoint3(path,z)
    println((i,z.lo-z.old,z.target-z.lo,z.pass,z.trace))
end
abspath(PROGRAM_FILE)==(@__FILE__) && run148(parse(Int,only(ARGS)))
