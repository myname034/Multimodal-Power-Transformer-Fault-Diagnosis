function z=eff_tcn_forward(P,X)
for b=1:3
 R=X; dil=2^(b-1);
 for j=1:2
  k=(b-1)*2+j;
  W=P.(sprintf('W%d',k));
  W=W./sqrt(sum(W.^2,2)+1e-8).*P.(sprintf('g%d',k));
  X=max(causalConv(X,W,P.(sprintf('b%d',k)),dil),0);
 end
 if b==1,R=P.R*R;end
 X=max(X+R,0);
end
z=P.headW*mean(X,2)+P.headB;
end
function Y=causalConv(X,W,b,dil)
T=size(X,2);D=size(X,1);Z=cell(3,1);Z{1}=X;
for k=1:2
 s=k*dil;
 if s<T,zero=zeros(D,s,'single');if isa(X,'dlarray'),zero=dlarray(zero);end;Z{k+1}=[zero,X(:,1:T-s)];else,zero=zeros(D,T,'single');if isa(X,'dlarray'),zero=dlarray(zero);end;Z{k+1}=zero;end
end
Y=W*vertcat(Z{:})+b;
end
