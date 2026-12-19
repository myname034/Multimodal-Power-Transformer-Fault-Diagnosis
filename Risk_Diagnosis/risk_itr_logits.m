function logits=risk_itr_logits(P,F,nHeads,nBlocks)
C=F-mean(F,2); F=C./sqrt(mean(C.^2,2)+1e-5);
Z=P.embedW*F'+P.embedB;d=size(Z,1);assert(mod(d,nHeads)==0);dh=d/nHeads;
for b=1:nBlocks
 Q=P.(sprintf('qW%d',b))*Z+P.(sprintf('qB%d',b));
 K=P.(sprintf('kW%d',b))*Z+P.(sprintf('kB%d',b));
 V=P.(sprintf('vW%d',b))*Z+P.(sprintf('vB%d',b));
 H=cell(nHeads,1);
 for h=1:nHeads
  ix=(h-1)*dh+(1:dh);q=Q(ix,:);k=K(ix,:);v=V(ix,:);
  a=(q'*k)/sqrt(dh);a=a-max(a,[],2);e=exp(a);a=e./(sum(e,2)+1e-8);
  H{h}=v*a';
 end
 A=P.(sprintf('oW%d',b))*vertcat(H{:})+P.(sprintf('oB%d',b));
 Z=lnp(Z+A,P.(sprintf('ln1g%d',b)),P.(sprintf('ln1b%d',b)));
 U=P.(sprintf('ff1W%d',b))*Z+P.(sprintf('ff1B%d',b));
 U=0.5*U.*(1+tanh(sqrt(2/pi)*(U+0.044715*U.^3)));
 U=P.(sprintf('ff2W%d',b))*U+P.(sprintf('ff2B%d',b));
 Z=lnp(Z+U,P.(sprintf('ln2g%d',b)),P.(sprintf('ln2b%d',b)));
end
logits=mean(P.headW*Z+P.headB,2);
end
function Y=lnp(X,g,b)
m=mean(X,1);c=X-m;Y=(c./sqrt(mean(c.^2,1)+1e-5)).*g+b;
end
