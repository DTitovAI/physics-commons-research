// Independent floating-point diagnostic. Trapezoids in time, omega = sigma = 1, no angular scattering.
function test(k,n) {
    const dt=120/n, r=0.1, G=new Float64Array(n+1), H=new Float64Array(n+1);
    let integral=0;
    for(let i=1;i<=n;i++){
        const t=i*dt;
        G[i]=t*Math.exp(-0.5*(k*t)**2);
        let acc=0;
        for(let j=1;j<i;j++) acc+=G[i-j]*H[j];
        H[i]=-G[i]-dt*acc;
        integral+=(i===n?0.5:1)*Math.exp(-2*r*t)*H[i]**2;
    }
    return 2*r*dt*integral;
}
let total=0;
for(let i=1;i<=3;i++) {
    const vals=[1500,3000,6000].map(n=>test(i/1000,n));
    const ext=(64*vals[2]-20*vals[1]+vals[0])/45;
    console.log("m",i,vals.map(x=>x.toFixed(11)).join(" "),ext.toFixed(11));
    total+=ext/3;
}
console.log("extrapolated mixture",total.toFixed(11));
if(!(total>0.4950426405 && total<0.4950426450)) throw Error("check resolution and cutoff");
