include("summary076.jl")
function run77()
    orig=Dict((t.i,t.side,t.kind,t.cap)=>t.best for t in rows3("E076.csv") if t.mode==2 && t.rev==0)
    rows=NamedTuple[]
    for i=1:48,side in (-1,1),kind in ("entry","exit","joint","independent")
        now()<limit3 || return
        book=accountbook(d049(i,side),Symbol(kind))
        v=orig[i,side,kind,32]
        w=orig[i,side,kind,4]
        pl,ps=v,w
        for floor in 46:50
            a,b=[accountvalue(book,3,cap;minimumheld=floor) for cap in (32,4)]
            @assert 0<=b.best<=a.best<=pl && b.best<=ps
            @assert floor!=50 || a.best==0
            for (cap,z) in ((32,a),(4,b))
                verify76((;i,side,kind,mode=3,rev=0,cap,z.best,plan=ticketword(z.chosen)),floor)
            end
            pl,ps=a.best,b.best
            push!(rows,(;i,side,kind,floor,v,w,pl,ps,interaction=pl+w-ps-v,longplan=ticketword(a.chosen),shortplan=ticketword(b.chosen)))
        end
    end
    write3("E077.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run77()
