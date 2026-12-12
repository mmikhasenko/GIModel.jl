/* Dimensionless oscillator units: hbar=m=omega=1. */
(function(root){
function oscillatorPair(beta,x){const ground=Math.sqrt(beta)/Math.PI**.25*Math.exp(-((beta*x)**2)/2);return [ground,(2*(beta*x)**2-1)/Math.sqrt(2)*ground];}
function gaussian(a){return {T:a/4,V:1/(4*a),E:(a+1/a)/4};}
function cornell(beta,mu,b,k){const T=3*beta*beta/(4*mu),linear=2*b/(Math.sqrt(Math.PI)*beta),coulomb=-2*k*beta/Math.sqrt(Math.PI);return {T,linear,coulomb,E:T+linear+coulomb};}
function eigenvalues(matrix){const a=matrix.map(r=>r.slice()),n=a.length;
 for(let iter=0;iter<100*n*n;iter++){let p=0,q=0,max=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(a[i][j])>max){max=Math.abs(a[i][j]);p=i;q=j;}if(max<1e-12)break;
 const theta=.5*Math.atan2(2*a[p][q],a[q][q]-a[p][p]),c=Math.cos(theta),s=Math.sin(theta),ap=a[p][p],aq=a[q][q],off=a[p][q];
 for(let i=0;i<n;i++)if(i!==p&&i!==q){const x=a[i][p],y=a[i][q];a[i][p]=a[p][i]=c*x-s*y;a[i][q]=a[q][i]=s*x+c*y;}
 a[p][p]=c*c*ap-2*s*c*off+s*s*aq;a[q][q]=s*s*ap+2*s*c*off+c*c*aq;a[p][q]=a[q][p]=0;
 }return a.map((r,i)=>r[i]).sort((a,b)=>a-b);}
function ritz(N,beta,lambda){
 // Even oscillator states n=0,2,... . Include the two extra x² intermediate
 // states before projecting x⁴: (P x² P)² would give a wrong edge element.
 const d=2*N+3,x2=(n,m)=>n===m?n+.5:Math.abs(n-m)===2?Math.sqrt((Math.min(n,m)+1)*(Math.min(n,m)+2))/2:0;
 const H=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{let n=2*i,m=2*j,x4=0;for(let k=0;k<d;k++)x4+=x2(n,k)*x2(k,m);const xx=x2(n,m),pp=n===m?xx:-xx;return beta*beta*pp/2+xx/(2*beta*beta)+lambda*x4/beta**4;}));return {H,energies:eigenvalues(H)};
}
const api={oscillatorPair,gaussian,cornell,ritz,eigenvalues};if(typeof module!=='undefined')module.exports=api;else root.Variational=api;
})(globalThis);
