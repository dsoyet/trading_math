include("E139.jl")
function run140()
    path=joinpath(phase3,"E140.csv")
    for k=1:4,src in rows3("E139-$k.csv")
        i=src.i
        now()+Minute(2)<limit3 || return
        seen3(path,"$i,0.25") && continue
        x=randn(Xoshiro(2110000+i),4098)
        q=parse.(Int,split(src.q,':'))
        best=q
        v=exact67(x,q,0:0,.25).v
        applied=0
        for j in (99,98,95,90,80,60,40,20,10,0)
            y=div.(q.*(10^7+j),10^7,RoundNearest)
            maximum(abs,y)<=grid67 || continue
            t=exact67(x,y,0:0,.25)
            if t.ok && isempty(t.bad) && t.v>v
                best=y
                applied=j
                v=t.v
            end
        end
        z=witness139(i,src,x,(best,"EXACT:$applied"))
        checkpoint3(path,z)
        println((i,applied,z.lo-z.target,z.pass))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run140()
