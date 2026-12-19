function Z=fault_tcn_logits(P,X,c)
B=size(X,3);
        H=X;
        for b=1:numel(c.dilations)
            R=H;dil=c.dilations(b);
            for j=1:2
                k=(b-1)*2+j;
                W=P.(sprintf('W%d',k));
                W=W./sqrt(sum(W.^2,2)+1e-8).*P.(sprintf('g%d',k));
                H=convCausal(H,W,P.(sprintf('b%d',k)),dil);
                H=max(H,0);
            end
            if b==1,R=linear3(P.resW,R);end
            H=max(H+R,0);
        end
        Uavg=reshape(mean(H,2),c.h,B);
        Umax=reshape(max(H,[],2),c.h,B);
        U=cat(1,Uavg,Umax);
Z=P.headW*U+P.headB;
end

function Y=linear3(W,X)
Y=reshape(W*reshape(X,size(X,1),[]),size(W,1),size(X,2),size(X,3));
end
function H=convCausal(X,W,b,dil)
[D,T,B]=size(X);q=cell(3,1);q{1}=X;
for j=1:2
    s=j*dil;if s<T,q{j+1}=cat(2,zeros(D,s,B,'single'),X(:,1:T-s,:));else,q{j+1}=zeros(D,T,B,'single');end
end
H=linear3(W,cat(1,q{:}))+b;
end
