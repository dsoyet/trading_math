include("E164.jl")
function read163(name; body=read(joinpath(@__DIR__,"../results",name*".csv"),String))
    lines=split(chomp(replace(body,"\r"=>"")),'\n')
    keys=Tuple(Symbol.(split(lines[1],',')))
    T=NamedTuple{keys,Tuple{[k in (:account,:mode,:kind) ? Symbol : Int for k in keys]...}}
    function parse163(::Type{T},l) where T
        v=split(l,',')
        T(ntuple(j->fieldtype(T,j)==Symbol ? Symbol(v[j]) : parse(Int,v[j]),Val(fieldcount(T))))
    end
    [parse163(T,l) for l in lines[2:end]]
end
function panel163(data,z=:U,e=100000,cap=4)
    Dict((x.path,x.kind,x.K,x.mode)=>x for x in data if x.account==z && x.e==e &&
        x.cap==(x.mode in (:A,:B,:L,:G) ? 4 : cap))
end
function paired163(d,h,k;ids=1:24)
    [NamedTuple{modes163}(Tuple(d[(i,h,k,m)].now for m in modes163)) for i in ids]
end
function sums163(v)
    NamedTuple{modes163}(Tuple(sum(x[m] for x in v) for m in modes163))
end
function brief163(d)
    for h in kinds163,k in ks163
        k>64 && h!=:joint && continue
        v=paired163(d,h,k)
        s=sums163(v)
        println(join((h,k,values(s)...,count(x->x.C>x.B,v),count(x->x.C>0==x.B,v),count(x->x.B>0==x.C,v)),","))
    end
end
