module Check45
const CHECK3=true
println("Checking 45")
include("summary045.jl")

end
module Check46
const CHECK3=true
println("Checking 46")
include("summary046.jl")

end
module Check47
const CHECK3=true
println("Checking 47")
include("summary047.jl")

end
module Check49
const CHECK3=true
println("Checking 49")
include("summary049.jl")
write3("summary049.csv",summary49())
end
module Check52
const CHECK3=true
println("Checking 52")
include("summary052.jl")
write3("summary052.csv",summary52())
end
module Check53
const CHECK3=true
println("Checking 53")
include("summary053.jl")
write3("summary053.csv",summary53())
end
module Check55
const CHECK3=true
println("Checking 55")
include("summary055.jl")
write3("summary055.csv",summary55())
end
module Check58
const CHECK3=true
println("Checking 58")
include("summary058.jl")
write3("summary058.csv",summary58())
end
module Check59
const CHECK3=true
println("Checking 59")
include("summary059.jl")
write3("summary059.csv",summary59())
end
module Check61
const CHECK3=true
println("Checking 61")
include("summary061.jl")

end
module Check62
const CHECK3=true
println("Checking 62")
include("summary062.jl")

end
module Check66
const CHECK3=true
println("Checking 66")
include("summary066.jl")

end
module Check67
const CHECK3=true
println("Checking 67")
include("summary067.jl")

end
module Check70
const CHECK3=true
println("Checking 70")
include("summary070.jl")
audit70()
end
module Check72
const CHECK3=true
println("Checking 72")
include("summary072.jl")

end
module Check74
const CHECK3=true
println("Checking 74")
include("summary074.jl")

end
module Check75
const CHECK3=true
println("Checking 75")
include("summary075.jl")

end
module Check76
const CHECK3=true
println("Checking 76")
include("summary076.jl")
summary76()
rows=rows3("E077.csv")
@assert length(rows)==1920
for t in rows
    for (cap,best,plan) in ((4,t.ps,t.shortplan),(32,t.pl,t.longplan))
        verify76((;t.i,t.side,t.kind,mode=3,rev=0,cap,best,plan),t.floor)
    end
    @assert t.interaction==t.pl+t.w-t.ps-t.v
end
@assert count(t->t.floor==49 && t.pl>0,rows)==351
@assert count(t->t.floor==49 && 100t.ps<99t.pl,rows)==296
end
module Check78
const CHECK3=true
println("Checking 78")
include("summary078.jl")
summary78()
end
module Check48
include("E048.jl")
checks=rows3("E048-check.csv")
@assert length(checks)==1280
for r in rows3("E048.csv")
    m=hex2bytes(only(readlines(joinpath(phase3,r.file))))
    @assert length(m)==r.N==8192 && count(iszero,m)==r.positive
    @assert count(x->count_ones(x)==r.b+1,m)==r.interior
    @assert r.interior+r.singular+r.positive==8192
    for t in checks
        (t.b,t.m)==(r.b,r.m) || continue
        @assert t.mask==m[t.i] && t.status=="OPTIMAL"
    end
end
end
module Check69
include("E069.jl")
foreach(audit69,rows3("E069.csv"))
end
module Check71
include("E071.jl")
for t in rows3("E071.csv")
    @assert t==refine71(t.k,t.h,t.r,t.j)
end
end
module Check79
const CHECK3=true
include("E079.jl")
rows79=results79()
@assert length(rows79)==388
write3("E079.csv",rows79)
end
module Check80
const CHECK3=true
include("summary080.jl")
summary80()
end
module Check81
include("check081.jl")
check81()
end
module Check82
const CHECK3=true
include("E082.jl")
write3("E082.csv",reduce(vcat,(case82(k,m,r) for k=0:2 for m=1:3 for r=0:2)))
end
module Check83
const CHECK3=true
include("summary083.jl")
summary83()
end
module Strict83
include("check083.jl")
check83()
end
module Check84
const CHECK3=true
include("E084.jl")
run84()
end
module Check85
const CHECK3=true
include("summary085.jl")
summary85()
end
module Check86
const CHECK3=true
include("E086.jl")
write3("E086.csv",vcat(dist86(0),dist86(4)))
end
module Check87
const CHECK3=true
include("E087.jl")
run87()
end
module Check89
const CHECK3=true
include("summary089.jl")
summary89()
end
module Check90
include("E090b.jl")
for h in (1,2)
    blocks90(5,h;verify=true)
end
end
module Check91
include("summary091.jl")
summary91()
end
module Check92
const CHECK3=true
include("E092.jl")
run92()
end
module Check93
const CHECK3=true
include("E093.jl")
run93()
end
module Check94
const CHECK3=true
include("E094.jl")
run94()
end
module Check95
include("E095.jl")
setprecision(BigFloat,256) do
    rows=rows3("E095.csv")
    @assert [(z.u,z.w,z.l,z.n) for z in rows]==[(6,7,6,11),(5,18,1,48)]
    for z in rows
        p=(;z.left,z.right,z.s,z.base,z.h,z.z,z.r,z.v)
        @assert check95(z.u,z.w,big(z.l)//z.n,p)==(;z.elo,z.ehi,z.flo,z.fhi)
    end
end
end
module Check97
const CHECK3=true
include("E097.jl")
run97()
end
module Check99
const CHECK3=true
include("E099.jl")
run99()
end
module Check100
const CHECK3=true
include("E100.jl")
run100()
end
module Check101
const CHECK3=true
include("E101.jl")
run101()
end
module Check102
const CHECK3=true
include("E102.jl")
run102()
end
module Check103
const CHECK3=true
include("E103.jl")
run103()
end
module Check104
const CHECK3=true
include("E104.jl")
run104()
end
module Check105106
const CHECK3=true
include("E106.jl")
run105("E105",only(search105()))
run105("E106",search106())
end
module Check107
const CHECK3=true
include("E107.jl")
run107()
end
module Check108
const CHECK3=true
include("E108b.jl")
run108()
run108b()
end
module Check109
const CHECK3=true
include("E109.jl")
run109()
end
module Check110
const CHECK3=true
include("E110.jl")
run110()
end
module Check111
const CHECK3=true
include("E111.jl")
run111()
end
module Check112
const CHECK3=true
include("E112.jl")
run112()
end
module Check113
const CHECK3=true
include("E113.jl")
run113()
end
module Check114
const CHECK3=true
include("E114.jl")
small114()
write3("E114.csv",reduce(vcat,(case114(zs) for (_,zs) in groups3(t->(t.i,t.side,t.kind),rows3("E083.csv")))))
end
module Check115
const CHECK3=true
include("E115.jl")
run115()
end
module Check116
const CHECK3=true
include("E116.jl")
run116()
end
module Check117
const CHECK3=true
include("E117.jl")
run117()
end
module Check118
const CHECK3=true
include("E118.jl")
run118()
end
module Check119
const CHECK3=true
include("E119.jl")
run119(;audit=true)
end
module Summary119
const CHECK3=true
include("summary119.jl")
summary119()
end
module Check120
const CHECK3=true
include("E120.jl")
run120(;audit=true)
end
module Summary120
const CHECK3=true
include("summary120.jl")
summary120()
end
module Check121
const CHECK3=true
include("E121.jl")
run121()
end
module Check122
const CHECK3=true
include("E122.jl")
run122(;audit=true)
end
module Check123
const CHECK3=true
include("E123.jl")
run123()
end
module Check124
const CHECK3=true
include("E124.jl")
run124()
end
module Check125
const CHECK3=true
include("E125.jl")
run125(;audit=true)
end
module Check127
const CHECK3=true
include("E127.jl")
run127()
end
module Check128
const CHECK3=true
include("E128.jl")
run128()
end
module Check129
const CHECK3=true
include("E129.jl")
run129()
end
module Check130
const CHECK3=true
include("E130.jl")
run130()
end
module Check131
const CHECK3=true
include("E131.jl")
run131()
end
module Check132
const CHECK3=true
include("E132.jl")
run132()
end
module Check133
const CHECK3=true
include("E133.jl")
run133()
end
module Check134
const CHECK3=true
include("E134.jl")
run134()
end
module Check135
const CHECK3=true
include("E135.jl")
run135()
end
module Check136
const CHECK3=true
include("E136.jl")
run136()
end
module Check138
const CHECK3=true
include("E138.jl")
run138()
end
module Check143
include("summary143.jl")
summary143()
end
module Check145
const CHECK3=true
include("E145.jl")
run145(;audit=true)
end
module Check147
include("summary147.jl")
summary147()
end
module Check149
const CHECK3=true
include("E149.jl")
run149()
end
module Check150
const CHECK3=true
include("E150.jl")
run150()
end
module Check151
const CHECK3=true
include("E151.jl")
run151(;audit=true)
end
module Check152
const CHECK3=true
include("E152.jl")
run152()
end
module Check153
const CHECK3=true
include("E153.jl")
run153()
end
include("audit_extra3.jl")
