include("human_common.jl")
function psych()
    file=joinpath(dest,"E011.csv")
    rows=isfile(file) ? readlines(file) : [hheader]
    for (name,h) in (("rolling",Rules(rolling=true)),("feedback",Rules(feedback=.1)),("no3",Rules(no3=true)),
                     ("streak",Rules(streak=5)),("underwater",Rules(underwater=10)))
        for i in (1,13), g in (3,1,5,2,4)
            a=d009(g,i)
            x=a.r[8:265]
            for (scope,js) in (("original",[0]),("all",-3:3))
                record!(rows,file,a.id,3,name,scope,x,h,js;seconds=15.)
            end
            println(now()," ",name," ",a.id)
            flush(stdout)
        end
    end
end
psych()
