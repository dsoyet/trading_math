include("E078.jl")

struct Record80
    mask::Int # L,D,G,H and proportional D in bit 4
    gain::Int
    stats::NTuple{5,Int}
    word::String
end
function enumerate80(x,kind;verify=false)
    book=accountbook(x,kind)
    items=filter(o->o.t.b-o.t.a>=3,book.items)
    after=[[o for o in items if o.t.a>=a] for a=0:18]
    plan=Ticket[]
    records=Record80[]
    function visit(t,e,s,d,m,occ,longest,net,dd)
        if verify
            @assert brute80(x,kind,plan)==(m,e-50,dd)
        end
        push!(records,Record80(m,e-50,(length(plan),occ,longest,net,dd),
                               isempty(plan) ? "empty" : ticketword(plan)))
        for w in after[t+1]
            o=w.t
            l=o.b-o.a
            z=m
            e+w.hold>=47 || (z &= ~1)
            min(s+10w.u,e+w.h)>=0 || (z &= ~16)
            t==0 || o.a>=t+2 || (z &= ~4)
            (kind==:joint ? 4<=l<=9 : 6<=l<=7) || (z &= ~8)
            loss=max(dd,d-w.u,-w.amount÷10)
            loss<=5 || (z &= ~2)
            push!(plan,o)
            visit(o.b+2,e+w.l,min(s+10w.l,e+w.f),max(d-w.l,-w.tail÷10),
                  z,occ+l,max(longest,l),net+o.side*l,loss)
            pop!(plan)
        end
    end
    visit(0,50,50,0,31,0,0,0,0)
    records
end

# Direct Cartesian replay. Check the realized gaps, balances and running peaks.
function brute80(x,kind,plan)
    offsets=kind==:joint ? [(i,i) for i=-1:1] : [(i,j) for i=-1:1 for j=-1:1]
    m=31
    v=typemax(Int)
    dd=0
    for shifts in Iterators.product((offsets for _ in plan)...)
        b=p=50
        last=-100
        for (o,(i,j)) in zip(plan,shifts)
            a=o.a+i
            h=o.b+j
            @assert last<=a<h
            a-last>=2 || (m &= ~4)
            4<=h-a<=9 || (m &= ~8)
            last=h
            for k=a:h+1
                b+=k==a || k>h ? -1 : 2o.side*x[k+1]
                p=max(p,b)
                dd=max(dd,p-b)
                k>h || b>=47 || (m &= ~1)
                p-b<=5 || (m &= ~2)
                10b>=9p || (m &= ~16)
            end
        end
        v=min(v,b-50)
    end
    m,v,dd
end

function case80(i,side,kind)
    rec=enumerate80(d050(i,side),kind;verify=i<=2)
    base=maximum(r->r.gain,rec)
    rows=NamedTuple[]
    for pct=0:1,mask=0:15
        need=pct==1 && mask&2!=0 ? mask+14 : mask
        ok=filter(r->r.mask&need==need,rec)
        V,id=findmax(r->r.gain,ok)
        function profile(h)
            V==0 && return "NA"
            near=filter(r->1000r.gain>=h*V,ok)
            bounds=map(j->extrema(r->r.stats[j],near),1:5)
            join([length(near);collect(Iterators.flatten(bounds))],':')
        end
        fixed=base==0 ? missing : count(r->20r.gain>=19base,ok)
        push!(rows,(;i,side,kind,pct,mask,nonempty=length(ok)-1,positive=count(r->r.gain>0,ok),
                    lower=V,upper=V,status="EXACT",fixed,word=ok[id].word,
                    p900=profile(900),p950=profile(950),p990=profile(990),
                    p999=profile(999),p1000=profile(1000)))
    end
    rows
end
function run80()
    for i=1:64,side in (-1,1),kind in (:joint,:independent)
        now()<limit3 || return
        path=joinpath(phase3,"E080.csv")
        seen3(path,"$i,$side,$kind,1,15") && continue
        rows=case80(i,side,kind)
        atomic(path) do io
            if isfile(path)
                write(io,read(path))
            else
                println(io,join(keys(first(rows)),','))
            end
            for r in rows
                println(io,join(values(r),','))
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run80()
