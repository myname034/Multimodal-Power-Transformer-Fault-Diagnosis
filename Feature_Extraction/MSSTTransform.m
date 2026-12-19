function [img,S,f,tFrame]=MSSTTransform(t,x)
t=t(:);x=x(:);
assert(numel(x)==numel(t)&&numel(t)==4096&&all(isfinite(t))&&all(isfinite(x)));
dt=median(diff(t));assert(dt>0&&max(abs(diff(t)-dt))<.02*dt,'Time samples must be uniform.');
fs=1/dt;x=x-mean(x);half=512;nfft=4096;hop=32;sigma=.025;K=3;
tau=(-half:half)'/fs;g=exp(-tau.^2/(2*sigma^2));dg=-tau/sigma^2.*g;
ctr=0:hop:numel(x)-1;xp=[x(half+1:-1:2);x;x(end-1:-1:end-half)];
V=zeros(nfft/2+1,numel(ctr));D=V;ix=mod(-half:half,nfft)+1;
for c=1:numel(ctr)
 frame=xp(ctr(c)+(1:2*half+1));z=zeros(nfft,1);z(ix)=frame.*g;zz=fft(z)/sum(g);V(:,c)=zz(1:nfft/2+1);
 z(ix)=frame.*dg;zz=fft(z)/sum(g);D(:,c)=zz(1:nfft/2+1);
end
f=(0:nfft/2)'*fs/nfft;tFrame=t(1)+ctr/fs;
valid=abs(V)>max(abs(V(:)))*1e-4;
ratio=zeros(size(V));ratio(valid)=D(valid)./V(valid);omega=f-imag(ratio)/(2*pi);
map=zeros(size(V));good=valid&isfinite(omega)&omega>=0&omega<=fs/2;
map(good)=min(nfft/2+1,max(1,round(omega(good)/(fs/nfft))+1));dest=map;
for k=2:K
 next=zeros(size(dest));
 for c=1:numel(ctr),ok=dest(:,c)>0;next(ok,c)=map(dest(ok,c),c);end
 dest=next;
end
S=complex(zeros(size(V)));
for c=1:numel(ctr)
 ok=dest(:,c)>0;
 if any(ok),S(:,c)=accumarray(dest(ok,c),V(ok,c),[size(V,1),1],@sum,0);end
end
ref=max(abs(S(:)));assert(ref>0,'Zero MSST magnitude.');
dB=20*log10(max(abs(S)/ref,1e-12));fkeep=f<=1100;ckeep=ctr>=.05*(numel(x)-1)&ctr<=.95*(numel(x)-1);
assert(any(fkeep)&&any(ckeep));
vals=max(-50,min(0,flipud(dB(fkeep,ckeep))));
lut=jet(256);lut=lut(1:224,:);idx=1+round((size(lut,1)-1)*(vals+50)/50);
img=im2single(imresize(ind2rgb(idx,lut),[64 64]));
end
