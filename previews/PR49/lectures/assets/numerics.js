(function(root){
const C=(re,im=0)=>({re,im}), add=(a,b)=>C(a.re+b.re,a.im+b.im), mul=(a,b)=>C(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re), scale=(a,x)=>C(a.re*x,a.im*x), exp=x=>C(Math.cos(x),Math.sin(x));
function match(k,r,nu){const d=1/r-2*nu*r,den=d*d+k*k;const s=mul(exp(-2*k*r),C((d*d-k*k)/den,2*d*k/den));const exterior=x=>add(mul(C(0,1),exp(-k*x)),mul(mul(C(0,-1),s),exp(k*x)));const alpha=scale(exterior(r),1/(r*Math.exp(-nu*r*r)));return {s,alpha,exterior,value:x=>x<r?scale(alpha,x*Math.exp(-nu*x*x)):exterior(x)};}
const api={match};if(typeof module!=='undefined')module.exports=api;else root.VRGM=api;
})(globalThis);
