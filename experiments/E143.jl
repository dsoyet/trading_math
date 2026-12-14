include("E141.jl")
function run143()
    for i in (18,23)
        path=joinpath(phase3,"E143.csv")
        seen3(path,"$i,0.25") && continue
        now()+Minute(6)<limit3 || return
        src=only(rows3("E142-$i.csv"))
        @assert src.pass=="unresolved"
        x=randn(Xoshiro(2110000+i),4098)
        ans=search141(i,src,x;extended=true,slack=1e-5)
        z=witness139(i,src,x,ans)
        checkpoint3(path,z)
        println((i,z.lo-z.old,z.target-z.lo,z.pass,split(z.trace,'|')[1:3]))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run143()
