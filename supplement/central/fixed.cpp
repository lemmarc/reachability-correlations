// Integer enclosure of three central-slope inequalities on a closed grid.
// Compile separately with UPPER_GRID=0 and UPPER_GRID=1. See README.md.
#if !defined(UPPER_GRID) || (UPPER_GRID != 0 && UPPER_GRID != 1)
#error "Select grid 0 or 1"
#endif
#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

namespace central {
using I = std::int64_t;
using W = __int128_t;
constexpr I S = I(1) << 47;
constexpr I cap = I(1) << 60;
[[noreturn]] void stop(const char* msg) {
    std::cerr << "failed " << msg << std::endl;
    std::exit(2);
}
void demand(bool b, const char* msg) { if(!b) stop(msg); }
struct Refine {};
inline void need(bool b) { if(!b) throw Refine{}; }
inline I mag(I x) { return x < 0 ? -x : x; }
inline I ceil_pos(W a, I b) {
    need(a >= 0 && b > 0);
    const W q = (a+b-1) / b;
    need(q<=cap);
    return I(q);
}

// local coordinates range independently over [-1,1]. Order of terms is
// 1, X,Y,Z, X^2,Y^2,Z^2, XY,YZ,ZX. err is a uniform remainder radius.
// Every object passed to a primitive has total norm at most cap.
struct P {
    I a[10]{};
    I err=0;
    I lin() const { return mag(a[1])+mag(a[2])+mag(a[3]); }
    I quad() const {
        return mag(a[4])+mag(a[5])+mag(a[6])+mag(a[7])+mag(a[8])+mag(a[9]);
    }
    I rad() const { return lin()+quad()+err; }
    I norm() const { return mag(a[0])+rad(); }
    I low() const { return a[0]-rad(); }
    I high() const { return a[0]+rad(); }
    P widen(I d) const {
        need(0<=d && d<=cap-norm());
        P r=*this;
        r.err+=d;
        return r;
    }
};

inline P rat(I n,I d=1) {
    need(d>0);
    const W p=W(n)*S;
    const W c=p/d;
    need(-cap<c && c<cap);
    P r;
    r.a[0]=I(c);
    r.err=(p%d!=0);
    return r;
}
inline P operator+(const P& p,const P& q) {
    P r;
    for(int j=0;j<10;++j) r.a[j]=p.a[j]+q.a[j];
    r.err=p.err+q.err;
    need(r.norm()<=cap);
    return r;
}
inline P operator-(P p) { for(I &x:p.a) x=-x; return p; }
inline P operator-(const P& p,const P& q) { return p+(-q); }
inline P operator*(P p,I m) {
    need(-100000<=m && m<=100000 && W(mag(m))*p.norm()<=cap);
    for(I &x:p.a) x*=m;
    p.err*=mag(m);
    return p;
}
inline P operator/(P p,I m) {
    need(1<=m && m<=100000);
    if (m==1) return p;
    for(I &x:p.a) x/=m;
    p.err=(p.err+m-1)/m+10;
    return p;
}
inline P operator*(const P& p,const P& q) {
    const I lp=p.lin(),lq=q.lin(),hp=p.quad(),hq=q.quad();
    const I np=mag(p.a[0])+lp+hp+p.err;
    const I nq=mag(q.a[0])+lq+hq+q.err;
    need(W(np)*nq<=W(cap-12)*S);
    auto term=[&](int i,int j)->W{return W(p.a[i])*q.a[j];};
    auto ends=[&](int i)->W{return term(i,0)+term(0,i);};
    P r;
    r.a[0]=I(term(0,0)/S);
    for(int i=1;i<=3;++i) {
        const int j=i%3+1;
        r.a[i]=I(ends(i)/S);
        r.a[i+3]=I((ends(i+3)+term(i,i))/S);
        r.a[i+6]=I((ends(i+6)+term(i,j)+term(j,i))/S);
    }
    const W omitted=W(p.err)*nq+W(q.err)*(np-p.err)+W(hp)*(lq+hq)+W(lp)*hq;
    r.err=I((omitted+S-1)/S)+10;
    return r;
}
inline P sq(const P& a) { return a*a; }

// Any trial polynomial is valid if the residual bound succeeds.
P inverse(const P& a) {
    const I lower=a.low();
    need(lower>0);
    P y=rat(S,a.a[0]);
    y.err=0;
    for (int step=0;step<2;++step) {
        y=y*(rat(2)-a*y);
        y.err=0;
    }
    const I residual=(rat(1)-a*y).norm();
    return y.widen(ceil_pos(W(S)*residual,lower));
}

P positive(const P& a) {
    if(a.low()>=0) return a;
    if(a.high()<=0) return P{};
    // a_+ = a/2 + |a|/2. Charge the entire possible range of |a|/2.
    const I u=(a.norm()+3)/4;
    P gap;
    gap.a[0]=gap.err=u;
    return a/2 + gap;
}

// sum_{j>=0} z^j/(d*j+d+1), with d=1 (log remainder) or 2 (atanh tail)
P geom(const P& z,int d) {
    const I r=z.norm();
    need(r<=S/2);
    int k=1;
    while(k<24 && r<=S/(I(1)<<(k+1))) ++k;
    const int count=(48+k-1)/k;
    P p;
    for(int j=count-1;j>=0;--j) p=p*z+rat(1,d*j+d+1);
    return p.widen(1);
}
P log2rem(const P& z) {
    if(z.norm()<=S/8) return geom(z,1);
    need(z.norm()<S);
    const P b=inverse(rat(2)-z),w=z*b;
    // -log(1-z) = 2 atanh(z/(2-z)), with the removable zero separated
    return b+(sq(b)*w*2)*geom(sq(w),2);
}
P exp2rem(const P& z) {
    need(z.norm()<=S*3/2);
    P p=rat(1,21);
    for(int j=20;j>=2;--j) p=(rat(1)+z*p)/j;
    return p.widen(1);
}
P exponential(const P& z) {
    if(z.high()<=-40*S) return P{}.widen(1);
    I k=1;
    while(W(k)*(S/2-32)<z.norm()) k*=2;
    const P r=z/k;
    need(r.norm()<=S/2);
    P p=rat(1);
    for(int j=17;j>=1;--j) p=rat(1)+(r*p)/j;
    p=p.widen(1);
    for(;k>1;k/=2) p=sq(p);
    return p;
}

constexpr bool upper=UPPER_GRID;
constexpr int NV=upper ? 14 : 10, NL=upper ? 30 : 42, N=10;
static_assert(NV*NL==420 && S==140737488355328LL);
constexpr std::array<I,N> shifts{-160,-105,-68,-36,30,66,108,166,245,350};
struct Grid {
    P b[N],row[NV+1][NL+1][3*N];
    explicit Grid(const char* path) {
        std::ifstream input(path);
        auto next=[&](){
            I value=0;
            demand(bool(input>>value),"integer input");
            return value;
        };
        demand(next()==NV && next()==NL && next()==(upper ? 75 : -30) && next()==(upper ? 150 : 75) && next()==N,"mesh");
        for(int j=0;j<N;++j) {
            demand(next()==shifts[j],"shift list");
            b[j]=rat(shifts[j],100);
        }
        I least_fb=cap;
        for(auto& slab:row) for(auto& vertex:slab) {
            I mass=0,slope=0;
            for(int j=0;j<3*N;++j) {
                const I z=next();
                demand(-2000000000000LL<=z && z<=2000000000000LL,"row bound");
                if(j==0) demand(z<=-10000,"leading a");
                if(j==N) demand(z>=0,"leading f");
                if(j==2*N) demand(z>=100000,"leading g");
                if(j<N) mass+=z*shifts[j];
                if(N<=j && j<2*N) slope+=z*shifts[j-N];
                vertex[j]=rat(z,10000000000LL);
            }
            demand(0<mass && mass<(upper ? 10000000000000LL : 5000000000000LL) && slope>0,"corner dot products");
            least_fb=std::min(least_fb,slope);
        }
        input>>std::ws;
        demand(input.eof()&&!input.bad(),"end of file");
        std::cout<<"minimum fb * 10^12 = "<<least_fb<<std::endl;
    }
};

struct Box {
    I mid[3]{S/2,S/2,0};
    I half[3]{S/2,S/2,S/8};
    P variable(int j) const {
        P r;
        r.a[0]=mid[j];
        r.a[j+1]=half[j];
        return r;
    }
};
using Tests=std::array<P,3>;
struct Verifier {
    const Grid& grid;
    int iv=0, il=0;
    I nodes=0,good=0,outside=0,roots=0;
    int deepest=0;
    std::array<I,3> slack{cap,cap,cap};
    explicit Verifier(const Grid& g) : grid(g) {}

    Tests evaluate(const P& X,const P& Y,const P& R,const P& v,
                   const P& t,const P& h) const {
        const P one=rat(1),lambda=upper
            ? rat(3,4)+(one-v*10)*(rat(il)+Y)/40
            : (rat(il-12)+Y)/40;
        const P c=one+v*lambda,v2=sq(v),v3=v*v2,x=c*v3,z=c*h;
        const P iy=inverse(one-x);
        const P d0=lambda+sq(c)*v2*log2rem(x),e=one+v*d0;
        const P psi=sq(e)*exp2rem(e*h),H=e+h*psi;
        const P core=d0+t*((one-h)*psi-e),cost=h*(one-h)*sq(H);
        const P B=(c*t*(t+v2))/2-lambda*t-v,Bpos=positive(B);
        const P Z=c*v*(t-v2*2)*iy;
        const P H0=c*iy*sq(positive(t-v2*3))*(one+((sq(Z)-Z*5)/12));
        const P H1=c*sq(t)+rat(627,500)*R;
        const P gain=rat(2)-rat(17,50)*z;
        const P A=rat(31,50)*R+rat(3,50)*c*sq(t);
        const P Q=gain*A*2-Bpos*(one+(sq(Z)-Z*3)/6)*iy;

        const P w[2]{one-X,X},u[2]{one-Y,Y};
        P rows[3*N]{};
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            const P wt=w[i]*u[j];
            for(int q=0;q<3*N;++q)
                rows[q]=rows[q]+wt*grid.row[iv+i][il+j][q];
        }
        P mass;
        for(int j=0;j<N;++j) mass=mass+grid.b[j]*rows[j];
        const P d=(mass-v)*2*(one-v3*2)*inverse(one-v3);

        P F[N],logr[N],den[N];
        int index=-1;
        P maxlog;
        const bool ratios=t.low()>S/16;
        for(int j=0;j<N;++j) {
            const P b=grid.b[j],bv=b*v,a=bv*h*H;
            F[j]=b*core-sq(b)*(log2rem(bv)+cost*log2rem(-a));
            logr[j]=t*F[j];
            den[j]=one+a;
            if(ratios && logr[j].a[0]>maxlog.a[0]) {
                maxlog=logr[j];
                index=j;
            }
        }
        const P scale=index<0 ? one : exponential(-maxlog);
        const P it=ratios ? inverse(t) : P{};
        // P*scale, avoiding a large unscaled value near t=16.
        const P value=B*(H1*scale)+Bpos*((H0-H1)*scale)-z*gain*(sq(A)*scale);
        Tests answer{-scale,value-d*(B*scale),(Q-d)*scale};
        for(int j=0;j<N;++j) {
            P scaled_r,scaled_D;
            if(ratios) {
                scaled_r=(index==j ? one : exponential(logr[j]-maxlog));
                scaled_D=(scale-scaled_r)*it;
            } else {
                scaled_D=-F[j]*(one+logr[j]*exp2rem(logr[j]));
                scaled_r=one-t*scaled_D;
            }
            const P scaled_A_r=c*grid.b[j]*(one-h)*(one+h*H)*inverse(den[j])*scaled_r;
            const P scaled_E=B*scaled_D-scaled_A_r;
            answer[0]=answer[0]+rows[j]*scaled_D;
            answer[1]=answer[1]-rows[N+j]*scaled_D-rows[2*N+j]*scaled_E;
            answer[2]=answer[2]-rows[2*N+j]*scaled_D;
        }
        return answer;
    }

    void prove(Box box,int depth) {
        ++nodes;
        deepest=std::max(deepest,depth);
        const I size[3]{box.half[0]*3,box.half[1]*2,box.half[2]*48};
        const int biggest=int(std::max_element(size,size+3)-size);
        int split=biggest;
        try {
            const P X=box.variable(0),Y=box.variable(1),R=box.variable(2);
            const P t=sq(R),v=(rat(iv)+X)/(upper ? 140 : 100),h=t*v;
            if(h.low()>S) { ++outside; return; }
            const Tests answer=evaluate(X,Y,R,v,t,h);
            int worst=-1;
            for(int j=0;j<3;++j) {
                if(answer[j].low()>0) continue;
                if(worst<0 || W(answer[j].a[0])*answer[worst].norm() <
                                W(answer[worst].a[0])*answer[j].norm()) worst=j;
            }
            if(worst<0) {
                ++good;
                for(int j=0;j<3;++j) slack[j]=std::min(slack[j],answer[j].low());
                return;
            }
            const P& p=answer[worst];
            I best=-1;
            for(int j=0;j<3;++j) {
                if(size[j]*5<size[biggest]) continue;
                const I score=2*(mag(p.a[1+j])+mag(p.a[4+j]))
                                  +mag(p.a[j+7])+mag(p.a[7+(j+2)%3]);
                if(score>best) { best=score; split=j; }
            }
            if(best==0) split=biggest;
        } catch(Refine&) { split=biggest; }
        if(depth>=39 || box.half[split]%2 || box.half[split]<2) {
            std::cerr<<"cell "<<iv<<' '<<il<<" depth "<<depth<<'\n';
            for(int j=0;j<3;++j)
                std::cerr<<box.mid[j]<<" +/- "<<box.half[j]<<" (scaled)\n";
            stop("unresolved");
        }
        const I h=box.half[split]/2;
        box.half[split]=h;
        box.mid[split]-=h;
        prove(box,depth+1);
        box.mid[split]+=2*h;
        prove(box,depth+1);
    }

    void run() {
        for(iv=0;iv<NV;++iv) {
            for(il=0;il<NL;++il) for(int s=0;s<16;++s) {
                Box box;
                box.mid[2]=(2*s+1)*(S/8);
                prove(box,0);
                ++roots;
            }
            std::cout<<(iv+1)*NL<<" cells "<<nodes<<" visits "<<good<<" accepted "
                     <<outside<<" outside depth "<<deepest<<" scaled minima";
            for(I q:slack) std::cout<<' '<<q;
            std::cout<<std::endl;
        }
        demand(roots==6720 && nodes==2*(good+outside)-roots,"binary coverage");
        demand(good>0 && slack[0]>0 && slack[1]>0 && slack[2]>0,"leaf signs");
        std::cout<<"complete S="<<S<<std::endl;
    }
};
}
int main(int argc,char** argv) {
    using namespace central;
    demand(argc==2,"give only the integer grid file");
    const Grid grid(argv[1]);
    Verifier(grid).run();
}
