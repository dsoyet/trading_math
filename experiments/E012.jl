include("human_common.jl")
function d011(g,i)
    rho=(-.4,0.,.4)[g]
    seed=1110000+100g+i
    x=randn(Xoshiro(seed),69)
    for t=2:69
        x[t]=rho*x[t-1]+sqrt(1-rho^2)*x[t]
    end
    x./mean(abs,x[4:66])
end
function profiles()
    file=joinpath(dest,"E012.csv")
    rows=isfile(file) ? readlines(file) : [hheader]
    cases=[(k,"L$l",Rules(discrete=true,hold=l)) for k in (0,1,3) for l in (1,2,5)]
    append!(cases,[(k,"continuous",Rules()) for k in (0,1,3)])
    append!(cases,[(3,"D1",Rules(discrete=true,cap=.5,hold=2,dd=.1,no3=true)),
        (3,"D2",Rules(discrete=true,hold=5,entries=3,active=31)),
        (0,"D3",Rules(discrete=true,fee=.25))])
    for i=1:4, g in (2,1,3)
        id="D011-$g-$i"
        r=d011(g,i)
        for (k,name,h) in cases
            record!(rows,file,id,k,name,"all",r[4-k:66+k],h,-k:k;seconds=20.)
            println(now()," ",id," ",k," ",name)
            flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && profiles()
