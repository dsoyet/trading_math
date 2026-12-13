include("human_common.jl")
function batch(g)
    file=joinpath(dest,"E010-$g.csv")
    rows=isfile(file) ? readlines(file) : [hheader]
    @assert first(rows)==hheader
    for i in vcat([[j,j+12] for j=1:12]...)
        a=d009(g,i)
        for k in (1,3)
            x=a.r[11-k:262+k]
            for dd in (.01,.02,.05,.1,.2,.3)
                h=Rules(;dd)
                record!(rows,file,a.id,k,dd,"original",x,h,[0])
                record!(rows,file,a.id,k,dd,"all",x,h,-k:k)
                if dd==.05 && k==1
                    for skip=-1:1
                        record!(rows,file,a.id,k,dd,"skip$skip",x,h,setdiff(-1:1,[skip]))
                    end
                end
            end
        end
        println(now()," ",a.id)
        flush(stdout)
    end
end
batch(parse(Int,only(ARGS)))
