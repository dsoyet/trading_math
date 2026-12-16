include("E154.jl")
# Long ticket [i,j], one endpoint delayed by one, at least two periods.
function ticket(r,s,mode,cap=2)
    best=0
    for i in 1:4,j in i+1:5,q in 1:cap
        g=typemax(Int)
        for d in 0:1
            y=m=0
            for t in i+d*(mode==1):j+d*(mode==2)
                y+=q*r[t+1]
                m=max(m,y)
                if 4m-5y>5s
                    y=typemin(Int)
                    break
                end
            end
            g=min(g,y)
        end
        best=max(best,g)
    end
    best
end
function endpoints()
    io=IOBuffer()
    println(io,"id,S,ideal,entry,exit,entry1,exit1")
    for (i,r) in enumerate(artificial()),s in budgets
        println(io,join((i,s,ticket(r,s,0),ticket(r,s,1),ticket(r,s,2),
            ticket(r,s,1,1),ticket(r,s,2,1)),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E156.csv"),endpoints())
end
