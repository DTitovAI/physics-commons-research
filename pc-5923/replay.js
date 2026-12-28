// Arithmetic cross-check of plasma.cpp. Same seeds and discretization.
// Run with a modern JavaScript engine. The RNG uses 32-bit limbs.
function pic(np,grid,steps,runs,beta,nu,seed){
const {cos,sin,expm1,log,floor,pow,PI:pi,sqrt,max,imul}=Math;
class RNG {
 constructor(a,b){this.a=a>>>0;this.b=b>>>0}
 unif(){
 let a=this.a+0x7f4a7c15,b=this.b+0x9e3779b9+(a>=4294967296?1:0);this.a=a>>>0;this.b=b>>>0;
 let x=(a ^ ((a>>>30)|(b<<2)))>>>0,y=b^(b>>>30);
 function hi(a,b){let ah=a>>>16,al=a&65535,bh=b>>>16,bl=b&65535;return ah*bh+floor((al*bl/65536+ah*bl+bh*al)/65536)}
 let v=0x1ce4e5b9,w=0xbf58476d;
 a=imul(x,v); b=(hi(x,v)+imul(y,v)+imul(x,w))>>>0;
 x=(a^((a>>>27)|(b<<5)))>>>0;y=b^(b>>>27);
 v=0x133111eb;w=0x94d049bb;
 a=imul(x,v); b=(hi(x,v)+imul(y,v)+imul(x,w))>>>0;
 x=(a^((a>>>31)|(b<<1)))>>>0;y=(b^(b>>>31))>>>0;
 return (y*1048576+(x>>>12)+.5)/4503599627370496;
 }}
let g=new RNG(seed,0),dr=new RNG(seed^0x85a308d3,0x243f6a88), L=640,sig=.60,lam=.05
let X=new Float64Array(np),U=new Float64Array(np),Z=new Float64Array(np),field=new Float64Array(grid+1)
let X0=new Float64Array(np),U0=new Float64Array(np),Z0=new Float64Array(np),quiet=new Float64Array(grid+1)
function inject(i){X[i]=L*g.unif();U[i]=sig*sqrt(-2*log(g.unif()))*cos(2*pi*g.unif());Z[i]=-2*sig*sig*log(g.unif());X0[i]=X[i];U0[i]=U[i];Z0[i]=Z[i]}
for(let i=0;i<np;i++)inject(i)
let work=0,cosine=0,heat=0,past=0,edge=0,electric=0,transfer=0,paired=0,pairedWork=0;
function stream(dt){let p=-expm1(-dt),pc=-expm1(-nu*dt);for(let i=0;i<np;i++){if(g.unif()<p){inject(i);continue}if(nu&&g.unif()<pc){let b=U[i]*U[i]+Z[i];let agree=2*g.unif()-1,b0=U0[i]*U0[i]+Z0[i];U[i]=sqrt(b)*agree;Z[i]=max(0,b-U[i]*U[i]);U0[i]=sqrt(b0)*agree;Z0[i]=max(0,b0-U0[i]*U0[i])}X[i]+=dt*U[i];X[i]-=L*floor(X[i]/L);X0[i]+=dt*U0[i];X0[i]-=L*floor(X0[i]/L)}}
let pot=(s)=>s*s*(3-2*s)
for(let i=-20;i<runs;i++){
let k=1+floor(8*dr.unif()),phase=2*pi*dr.unif(),d=.00075*beta/(beta-1)*pow(dr.unif(),1/beta);
if(i>=0)for(let p=0;p<np;p++)cosine+=cos(1.5*U[p])
for(let t=0;t<steps+4;t++){
let pulse=t<4,dt=pulse?d/4:(1-d)/steps,kick=pulse?pot((t+1)*.25)-pot(t*.25):0;stream(dt/2)
field.fill(0)
// These thermal samples see the same jumps as the driven ones and no electric field.
quiet.fill(0)
for(let x of X0){let h=x*(grid/L),j=floor(h),w=h-j;quiet[j]+=(1-w)/np;quiet[j+1]+=w/np}
quiet[0]+=quiet[grid];let s0=0,m0=0
for(let j=0;j<grid;j++){let b=lam*(quiet[j]-1/grid);quiet[j]=s0+.5*b;s0+=b;m0+=quiet[j]/grid}
for(let p=0;p<np;p++){let h=X[p]*(grid/L),j=floor(h),w=h-j;field[j]+=(1-w)/np;field[j+1]+=w/np}
field[0]+=field[grid];let sum=0,mid=0
for(let j=0;j<grid;j++){let b=lam*(field[j]-1/grid);field[j]=sum+.5*b;sum+=b;mid+=field[j]/grid}
for(let j=0;j<grid;j++)field[j]-=mid;field[grid]=field[0]
if(i>=0)for(let j=0;j<grid;j++){electric+=dt*field[j]*field[j]*L/(2*lam*grid);let z=field[j]-(quiet[j]-m0);paired+=dt*z*z*L/(2*lam*grid);quiet[j]=z}
quiet[grid]=quiet[0]
for(let p=0;p<np;p++){let g=X[p]*(grid/L),j=floor(g),w=g-j;let e=dt*((1-w)*field[j]+w*field[j+1]),z=pulse?kick*sin(2*pi*k*X[p]/L+phase):0,inc=e+z,u=U[p]+.5*inc,ko=.5*(U[p]*U[p]+Z[p]);U[p]+=inc;if(i>=0){let kn=.5*(U[p]*U[p]+Z[p]);work+=z*u;transfer+=e*u;
let q=X0[p]*(grid/L),l=floor(q),r=q-l;
pairedWork+=dt*(((1-w)*quiet[j]+w*quiet[j+1])*u-((1-r)*quiet[l]+r*quiet[l+1])*U0[p]);
heat+=dt*(.5*(ko+kn)-1.5*sig*sig);past+=dt*.5*(max(0,ko-2)+max(0,kn-2));edge+=max(0,kn-2)-max(0,ko-2)}}
stream(dt/2)
}}
let c=1/(np*runs),y=2./sig;let f=0,b=1;for(let i=0;i<80;i++){f+=b/(2*i+1); b*=-y*y/2/(i+1)}let erfc=1-y*sqrt(2/pi)*f
let bath=.5*sig*sig*((3-y*y)*erfc+3*sqrt(2/pi)*y*exp1(-.5*y*y));function exp1(v){return Math.exp(v)}
return [np,grid,steps,runs,beta,nu,...[cosine*c,work*c,heat*c,past*c-bath,edge*c,electric/runs,transfer*c,paired/runs,pairedWork*c].map(x=>x.toPrecision(7))]}
for(let ref of [1,2]) for(let b of [4,8]) for(let nu of [0,.005]){
 let row=pic(4096*ref,128*ref,6*ref,160,b,nu,20261228+ref*109+b*671+nu*1e5)
 console.log(row.join(" "))
}
