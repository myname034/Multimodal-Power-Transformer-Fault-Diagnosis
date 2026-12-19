function H=SwinTransformer(patches,P,branch,cfg)
if nargin<4,cfg=risk_config();end
g=cfg.imageSize/cfg.patchSize;
assert(isequal(size(patches),[3*cfg.patchSize^2 g^2]));
switch branch
 case 'ir'
  H=P.irPatch*patches+P.irPatchB; prefix='irSwin';
 case 'msst'
  H=P.msPatch*patches+P.msPatchB; prefix='msSwin';
 otherwise
  error('Unknown visual branch.');
end
for b=1:2
 H=swin_stage(H,P,sprintf('%s%d',prefix,b),cfg,(b-1)*cfg.swinShift);
end
end

function H=swin_stage(H,P,s,cfg,shift)
d=size(H,1); g=cfg.imageSize/cfg.patchSize; w=cfg.swinWindow;
nHeads=cfg.swinHeads; dh=d/nHeads;
assert(mod(g,w)==0 && mod(d,nHeads)==0 && shift<w);
grid=reshape(1:g*g,g,g).';
if shift>0, grid=circshift(grid,[-shift -shift]); end
[rr,cc]=ndgrid(0:w-1,0:w-1);
r=rr(:); c=cc(:);
rel=1+(r-r.'+w-1)+(c-c.'+w-1)*(2*w-1);
parts=cell((g/w)^2,1); ids=[]; j=0;
for row=1:w:g
 for col=1:w:g
  idx=reshape(grid(row:row+w-1,col:col+w-1),1,[]);
  T=H(:,idx); U=ln(T,P.([s 'ln1g']),P.([s 'ln1b']));
  Q=P.([s 'Q'])*U+P.([s 'QB']);
  K=P.([s 'K'])*U+P.([s 'KB']);
  V=P.([s 'V'])*U+P.([s 'VB']);
  origR=floor((idx(:)-1)/g); origC=mod(idx(:)-1,g);
  mask=(abs(origR-origR.')>=w)|(abs(origC-origC.')>=w);
  heads=cell(nHeads,1); B=P.([s 'relbias']);
  for h=1:nHeads
   ix=(h-1)*dh+(1:dh);
   A=Q(ix,:)'*K(ix,:)/sqrt(dh)+reshape(B(rel(:),h),w*w,w*w);
   if shift>0,A=A-single(1e4*mask);end
   E=exp(A-max(A,[],2)); A=E./(sum(E,2)+1e-8);
   heads{h}=V(ix,:)*A';
  end
  T=T+P.([s 'O'])*vertcat(heads{:})+P.([s 'OB']);
  U=ln(T,P.([s 'ln2g']),P.([s 'ln2b']));
  U=P.([s 'ff1W'])*U+P.([s 'ff1B']);
  U=0.5*U.*(1+tanh(sqrt(2/pi)*(U+0.044715*U.^3)));
  T=T+P.([s 'ff2W'])*U+P.([s 'ff2B']);
  j=j+1;parts{j}=T;ids=[ids idx];
 end
end
H=cat(2,parts{:});[~,order]=sort(ids);H=H(:,order);
end

function Y=ln(X,g,b)
C=X-mean(X,1);Y=C./sqrt(mean(C.^2,1)+1e-5).*g+b;
end
