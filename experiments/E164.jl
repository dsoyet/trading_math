isdefined(@__MODULE__, :study163) || include("E163.jl")
# One report: exact fill clock of first nonzero trade, no further updates.
function feedback164(book,bands,kind,k;accounts=(1,2,3,10,6,7))
    menu=menus163(bands,k)
    groups=[Int[] for _ in 1:17*book.n]
    for j in 2:length(book.plans)
        t,_,_,x=book.arcs[book.plans[j][1]]
        push!(groups[17t+9+x],j)
    end

    eligible=[findall(h->allowed163(h,4,t),modes163) for t in 0:71]
    answer=zeros(Int,9,length(accounts))
    # Truncating each conditional optimum below at zero preserves the
    # root value because the root can decline the entire trade.
    for ids in groups
        isempty(ids) && continue
        firstvalue=fill(NA163,size(answer))
        branch=similar(firstvalue)
        for d in -k:k
            fill!(branch,0)
            @inbounds for j in ids
                q=book.plans[j]
                x=bands[65+d,q[1]]
                if kind==:joint
                    for l in 2:4
                        x=cat163(x,bands[65+d,q[l]])
                    end
                elseif kind==:mix && d==0
                    neg=pos=x
                    for l in 2:4
                        neg=cat163(neg,menu[q[l],2])
                        pos=cat163(pos,menu[q[l],3])
                    end
                    x=worst163(neg,pos)
                else
                    for l in 2:4
                        col=kind==:mix ? (d<0 ? 2 : 3) :
                            (kind==:ind || kind163(book.arcs[q[l]])==kind ? 4 : 1)
                        x=cat163(x,menu[q[l],col])
                    end
                end
                x.g>0 || continue
                for (a,h) in enumerate(accounts)
                    good163(x,accounts163[h]) || continue
                    for mode in eligible[1+book.tags[j]]
                        branch[mode,a]=max(branch[mode,a],x.g)
                    end
                end
            end
            firstvalue.=min.(firstvalue,branch)
            all(firstvalue.<=answer) && break
        end
        answer.=max.(answer,firstvalue)
    end
    answer
end
function study164(i)
    r=path163(i)
    book=book163(r)
    bands=bands163(r,book)
    io=IOBuffer()
    accounts=(1,2,3,10,6,7)
    each163(r,book,64) do kind,k,s
        kind in (:joint,:ind,:mix,:entry) && k in (16,64) || return
        ids,_=select163(book,s,0)
        fb=feedback164(book,bands,kind,k;accounts)
        for (a,h) in enumerate(accounts),(m,mode) in enumerate(modes163)
            j=findfirst(==((mode,4)),configs163)
            fixed=s[ids[j,h]].g
            @assert fb[m,a]>=fixed
            println(io,join((i,kind,k,accounts163[h]...,mode,fixed,fb[m,a]),","))
        end
    end
    String(take!(io))
end
function batch164()
    body=fill("",6)
    Threads.@threads for i in 1:6
        body[i]=study164(i)
    end
    "path,kind,K,account,e,m,mode,fixed,adaptive\n"*join(body)
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E164.csv"),batch164())
end
