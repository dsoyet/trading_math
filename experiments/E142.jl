include("E141.jl")
function run142(ids)
    for i in ids
        path=joinpath(phase3,"E142-$i.csv")
        seen3(path,"$i,0.25") && continue
        now()+Minute(6)<limit3 || return
        src=only(t for t in rows3("E141-$(mod1(i,4)).csv") if t.i==i && t.pass=="unresolved")
        x=randn(Xoshiro(2110000+i),4098)
        ans=search141(i,src,x;extended=true)
        z=witness139(i,src,x,ans)
        checkpoint3(path,z)
        println((i,z.lo-z.old,z.target-z.lo,z.pass,z.trace))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run142(parse.(Int,ARGS))
