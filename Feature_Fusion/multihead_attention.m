function Z=multihead_attention(Q,K,V,h)
D=size(Q,1);assert(mod(D,h)==0,'Head count must divide the projection dimension.');
if h==1,Z=risk_scaled_dot_attention(Q,K,V);return;end
w=D/h;parts=cell(h,1);
for j=1:h
    ix=(j-1)*w+(1:w);
    parts{j}=risk_scaled_dot_attention(Q(ix,:),K(ix,:),V(ix,:));
end
Z=vertcat(parts{:});
end
