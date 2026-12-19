function [pred,probNon,route]=predict_risk_cascade(F,Ptc,Pi)
Ptc=numeric_parameters(Ptc); Pi=numeric_parameters(Pi);
N=size(F,3);pred=zeros(N,1);probNon=zeros(N,1);
for i=1:N
 z=eff_tcn_forward(Ptc,F(:,:,i));probNon(i)=double(1/(1+exp(-z)));
end
route=probNon>=0.5;
for i=find(route)'
 [~,k]=max(risk_itr_logits(Pi,F(:,:,i),4,2));pred(i)=k;
end
end

function P=numeric_parameters(P)
names=fieldnames(P);
for i=1:numel(names)
    name=names{i};
    if isa(P.(name),'dlarray'), P.(name)=extractdata(P.(name)); end
    if isa(P.(name),'gpuArray'), P.(name)=gather(P.(name)); end
end
end
