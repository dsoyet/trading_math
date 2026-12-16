include("summary163.jl")
const radii163=(ks163...,512,1024,2048)
const clocknames163=("共同","独立","部分相关","只动入场","只动增持","只动减持","只动平仓")
ksfor163(h)=h==:joint ? radii163 : ks163[1:8]
pct163(a,b)=b==0 ? "—" : string(round(100*a/b,digits=1))
med163(v)=isempty(v) ? "—" : sort(v)[cld(length(v),2)]
function tables163(data,fb,extra,radii,free,duration)
    io=IOBuffer()
    put(xs...)=println(io,"|",join(xs,"|"),"|")
    function title(name,note,cols)
        println(io,"\n## ",name,"\n\n",note,"\n")
        put(split(cols)...)
        put(fill("---",length(split(cols)))...)
    end
    println(io,"# E163–167 | 时间平移曲线与配对表\n\n每路独立优化后相加。标准 50% 首仓，24 条路径。U 无账户限制，P 峰值，R 本金。0 分母记 —。")
    p=panel163(data)
    title("无约束收益","相对自身为总值除以该模式 K=0 总值。相对 A 用同 K 的 A 总值。各格按 A/B/C/D/E/F 排列。正值为保留条数，基数各为 24。","误差 K 最优值 自身% 同K自由% 正值条数")
    for (h,label) in zip(kinds163,clocknames163),k in ksfor163(h)
        s=sums163(paired163(p,h,k))
        b=sums163(paired163(p,h,0))
        pack(f)=join([f(m) for m in modes163[1:6]],"/")
        put(label,k,pack(m->s[m]),pack(m->pct163(s[m],b[m])),pack(m->pct163(s[m],s.A)),
            pack(m->count(i->p[(i,h,k,m)].now>0,1:24)))
    end
    title("首仓与增持","I负、I正是小启禁令代价减首仓自由时同一禁令代价。J=C+Z−D−E。统计 J 正/零/负。","误差 K A−B A−C C−D C−E I负 I正 J符号 C胜平负")
    for (h,label) in zip(kinds163,clocknames163),k in ksfor163(h)
        v=paired163(p,h,k)
        s=sums163(v)
        signs(f)=join((count(x->f(x)>0,v),count(x->f(x)==0,v),count(x->f(x)<0,v)),"/")
        put(label,k,s.A-s.B,s.A-s.C,s.C-s.D,s.C-s.E,s.C-s.D-s.A+s.L,s.C-s.E-s.A+s.G,
            signs(x->x.C+x.Z-x.D-x.E),signs(x->x.C-x.B))
    end
    title("风险和冻结计划","初始权益 200。每格顺序 A/B/C/D/E/F。收益为重选总值。回撤为各路最坏实际峰谷百分比的均值，损失为各路最大本金损失的均值。冻结列统计仍可行且正利条数、所有冻结计划的平均最坏回撤（越界后机械续算）。","保护 误差 K 收益 回撤% 本金损失 冻结合格正利 冻结回撤%")
    for z in (:P,:R)
        d=panel163(data,z,200)
        for (h,label) in zip(kinds163,clocknames163),k in ksfor163(h)
            xs=[[d[(i,h,k,m)] for i in 1:24] for m in modes163[1:6]]
            pack(f)=join(f.(xs),"/")
            put(z,label,k,pack(v->sum(x.now for x in v)),pack(v->pct163(sum(x.ddN/x.ddD for x in v),24)),
                pack(v->round(sum(x.loss for x in v)/24,digits=1)),pack(v->count(x->x.safe==1 && x.frozen>0,v)),
                pack(v->pct163(sum(x.fddN/x.fddD for x in v),24)))
        end
    end
    title("生命周期与资本替代","阶段条数按 A 对同 K 无保护 U 的强/过渡/释放/无正机会。固定目标为同路 K=0 无约束 A 的一半。资金列为各模式从原始本金起需要额外利润的路径数/无穷条数。","状态 误差 K 阶段 A B C D E F A资金 B资金 C资金 D资金 E资金 F资金")
    for (z,e,m) in accounts163[2:end]
        d=panel163(data,z,e)
        for h in (:joint,:ind,:mix,:entry),k in (0,16,64)
            v=[d[(i,h,k,:A)] for i in 1:24]
            status=join((count(x->100*x.now<95*x.U,v),count(x->95*x.U<=100*x.now<100*x.U,v),
                count(x->x.now==x.U>0,v),count(x->x.U==0,v)),"/")
            s=sums163(paired163(d,h,k))
            fund(w)=string(count(i->d[(i,h,k,w)].xHalf>0,1:24),"/",count(i->d[(i,h,k,w)].xHalf<0,1:24))
            put(string(z,e,"/",m),h,k,status,values(s)[1:6]...,fund.(modes163[1:6])...)
        end
    end
    title("整数半径","各列为逐路最大半径的下中位，限无账户、K=0 正值路径。正值、自己一半、A 一半各分重选与冻结。−1 为零半径就达不到。64 为非共同错位的右删失端点。相对半径按逐路自己一半半径除以冻结计划典型段长，再取下中位。","误差 模式 正值 自半 A半 冻正 冻自半 冻A半 K/段长%")
    for h in kinds163,m in modes163[1:6]
        a=filter(x->x.kind==h && x.mode==m && x.account==:U && x.base>0,radii)
        put(h,m,[med163([x[key] for x in a]) for key in (:positive,:ownHalf,:Ahalf,:fPositive,:fOwnHalf,:fAhalf)]...,
            round(100med163([x.ownHalf/x.hold for x in a]),digits=1))
    end
    title("不同价格过程","独立增量、分段趋势、均值回归各 8 路，依次列 A/B/C/D/E/F。","误差 K 独立增量 分段趋势 均值回归")
    for h in (:joint,:ind,:entry,:mix),k in ksfor163(h)
        put(h,k,[join(values(sums163(paired163(p,h,k;ids=j:3:24)))[1:6],"/") for j in 1:3]...)
    end
    title("反馈","前六路。首笔成交后一次观察，按 A/B/C/D/E/F 列预定和反馈最优总值。","保护 权益 误差 K 预定 反馈")
    for j in (1,2,3,10,6,7),h in (:joint,:ind,:mix,:entry),k in (16,64)
        z,e,_=accounts163[j]
        v=filter(x->x.account==z && x.e==e && x.kind==h && x.K==k,fb)
        pack(f)=join([sum(x[f] for x in v if x.mode==m) for m in modes163[1:6]],"/")
        put(z,e,h,k,pack(:fixed),pack(:adaptive))
    end
    title("手数与时长","无账户，整窗基准与短窗配对 24 路，细化网格只比较前 3 路。首仓按比例换算。","样本 期数 步长 首仓% 误差 K A B C D E F")
    for (n,step,lim) in ((10,2,24),(5,2,24),(10,2,3),(10,1,3)),c in (2,4,6)
        x=n==10 && step==2 ? data : filter(v->v.n==n && v.step==step,extra)
        d=panel163(x,:U,100000,c)
        for h in (:joint,:ind,:mix),k in (0,4,16,64)
            put(lim,128n,step,100c÷8,h,k,values(sums163(paired163(d,h,k;ids=1:lim)))[1:6]...)
        end
    end
    title("独立错位逐期时钟","任意整数时点，不限订单数。间距 h 为相邻名义订单最小距离。A=B，C、F 三列按 25/50/75% 排列。","K h A=B C F")
    for (k,h) in unique([(x.K,x.spacing) for x in free])
        v=filter(x->x.K==k && x.spacing==h,free)
        pack(m)=join([sum(x[Symbol(m,c)] for x in v) for c in (25,50,75)],"/")
        put(k,h,sum(x.A for x in v),pack(:C),pack(:F))
    end
    title("单段定长","无账户。最多一段，若交易则名义持仓长度严格等于 H。另可空仓。胜平负按 C 对 B。","误差 K H K/H% A B C D E F 胜平负")
    for h in (:joint,:ind,:mix,:entry,:exit),k in filter(<=(256),ksfor163(h)),t in (128,256,512,1024,1280)
        v=filter(x->x.kind==h && x.K==k && x.hold==t,duration)
        put(h,k,t,pct163(k,t),[sum(x[m] for x in v) for m in modes163[1:6]]...,
            join((count(x->x.C>x.B,v),count(x->x.C==x.B,v),count(x->x.C<x.B,v)),"/"))
    end
    title("冻结计划与重选","无约束。冻结总值为 K=0 的同一计划在新半径的带符号最差净利，不事后换成空仓。各列按 A/B/C/D/E/F。","误差 K 重选 冻结 冻结仍正值")
    for (h,label) in zip(kinds163,clocknames163),k in ksfor163(h)
        v=[[p[(i,h,k,m)] for i in 1:24] for m in modes163[1:6]]
        put(label,k,join([sum(x.now for x in xs) for xs in v],"/"),join([sum(x.frozen for x in xs) for xs in v],"/"),
            join([count(x->x.frozen>0,xs) for xs in v],"/"))
    end
    title("更大时钟的界","允许更密决策和更多订单。无账户 A，主时钟为下界，等权混合扣费 DP 为上界。独立型另有 E167 精确值（安全间距）。","误差 K 下界 上界 绝对缺口 占上界%")
    for h in (:joint,:ind,:mix,:entry),k in ksfor163(h)
        low=sum(p[(i,h,k,:A)].now for i in 1:24)
        up=sum(p[(i,h,k,:A)].upper for i in 1:24)
        put(h,k,low,up,up-low,pct163(up-low,up))
    end
    String(take!(io))
end
function svg163(data)
    io=IOBuffer()
    println(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1200" viewBox="0 0 1440 1200">
    <rect width="1440" height="1200" fill="#F5F6F3"/><g font-family="Microsoft YaHei,Arial,sans-serif" fill="#182E39">
    <text x="55" y="60" font-size="32" font-weight="700">时间误差扩大后，哪些收益还能保留？</text>
    <text x="55" y="96" font-size="18">24 条配对路径 · 首仓上限 50% · 每格横距表示下一档误差半径，非等差时间轴</text>""")
    colors=("#162F44","#007970","#C4501C","#7753A6","#B38B00","#72828D")
    labels=("A 自由","B 一次性","C 小启","D 小启禁亏增","E 小启禁盈增","F 小启不增")
    for i in 1:6
        x=60+(i-1)*225
        println(io,"""<rect x="$x" y="125" width="22" height="7" fill="$(colors[i])"/><text x="$(x+33)" y="136" font-size="18">$(labels[i])</text>""")
    end
    un=panel163(data)
    for (j,(kind,z,metric,title)) in enumerate(((:joint,:U,1,"共同平移 · 自身收益保留率"),
        (:ind,:U,1,"独立错位 · 自身收益保留率"),(:mix,:U,2,"部分相关 · 相对同档 A 的收益"),
        (:entry,:U,2,"只动入场 · 相对同档 A 的收益"),(:joint,:P,3,"峰值保护 · 平均最坏回撤"),
        (:joint,:R,3,"本金保护 · 平均最坏回撤")))
        d=z==:U ? un : panel163(data,z,200)
        ks=ksfor163(kind)
        x=100+690*((j-1)%2)
        y=230+325*div(j-1,2)
        println(io,"""<rect x="$(x-60)" y="$(y-58)" width="662" height="305" fill="white" rx="12"/>
        <text x="$(x-35)" y="$(y-21)" font-size="20" font-weight="bold">$title</text>""")
        raw(m,k)=sum(d[(i,kind,k,m)].now for i in 1:24)
        function value(m,k)
            if metric==3
                return sum(d[(i,kind,k,m)].ddN/d[(i,kind,k,m)].ddD for i in 1:24)/24
            end
            raw(m,k)/(metric==1 ? raw(m,0) : raw(:A,k))
        end
        vmax=metric==3 ? 0.5 : 1.0
        for tick in 0:5
            yy=y+38tick
            println(io,"""<path d="M$x $yy h560" stroke="#DCE4E6"/><text x="$(x-8)" y="$(yy+5)" font-size="13" text-anchor="end">$(round(Int,vmax*(100-20tick)))%</text>""")
        end
        pos(t)=round(x+(t-1)*560/(length(ks)-1),digits=1)
        for (t,k) in enumerate(ks)
            println(io,"""<text x="$(pos(t))" y="$(y+214)" font-size="13" text-anchor="middle">$k</text>""")
        end
        for (l,m) in enumerate(modes163[1:6])
            points=join([string(pos(t),",",round(y+190*(1-value(m,k)/vmax),digits=1)) for (t,k) in enumerate(ks)]," ")
            dash=("none","8 4","none","6 3","3 3","1 4")[l]
            println(io,"""<polyline points="$points" fill="none" stroke="$(colors[l])" stroke-width="$(l in (1,3) ? 4 : 2.5)" stroke-dasharray="$dash" stroke-linejoin="round" stroke-linecap="round"/>""")
        end
    end
    println(io,"""<text x="55" y="1171" font-size="16">横轴 K（期） · 上四图无账户约束，下两图初始权益 200 · 各档重新优化，空仓计零 · 重合曲线见配套数表</text></g></svg>""")
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    data=read163.(("E163","E164","E165","E166","E167","E168"))
    write(joinpath(@__DIR__,"../PHASE4_TIMING_TABLES.md"),tables163(data...))
    write(joinpath(@__DIR__,"../results/timing163.svg"),svg163(data[1]))
end
