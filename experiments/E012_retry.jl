include("E012.jl")
function retry12()
    f=joinpath(dest,"E012-retry.csv")
    rows=isfile(f) ? readlines(f) : [hheader]
    for row in readlines(joinpath(dest,"E012.csv"))[2:end]
        cols=split(row,",")
        cols[5]=="TIME_LIMIT" || continue
        @assert cols[3]=="D1"
        g,i=parse.(Int,split(cols[1],"-")[2:3])
        h=Rules(discrete=true,hold=2,cap=.5,dd=.1,no3=true)
        record!(rows,f,cols[1],3,"D1","all",d011(g,i),h,-3:3;seconds=300.)
    end
end
retry12()
