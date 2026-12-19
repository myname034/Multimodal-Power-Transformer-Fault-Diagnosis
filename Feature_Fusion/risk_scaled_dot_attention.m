function Z=risk_scaled_dot_attention(Q,K,V)
D=size(Q,1);
A=(Q'*K)/sqrt(D);
A=A-max(A,[],2);
E=exp(A); A=E./(sum(E,2)+1e-8);
Z=V*A';
end
