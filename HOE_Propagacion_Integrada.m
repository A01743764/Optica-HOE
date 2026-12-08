function Q=HOE_Propagacion_Integrada(volFile,opts)
% Recalcula campo desde plano activo enterrado hasta pupila y plano virtual.
% Aproximacion hibrida: capas planas paralelas + pantalla STEP conformal.
% NO trazado curvo, no variacion local de espesor ni acoplamiento Bragg espacial.
% Coordenadas: z=0 cara aire/vidrio; ojo z=.6; imagen nominal z=-1.4.
root=fileparts(mfilename('fullpath'));
if nargin<1||isempty(volFile)
 a=dir(fullfile(root,'resultados_Volumetrico_*','volumetrico.mat'));
 [~,ix]=sort([a.datenum],'descend'); volFile='';
 for j=ix
  t=load(fullfile(a(j).folder,a(j).name),'opts');
  if abs(t.opts.dn-.026)<1e-12 && t.opts.shrink==0
   volFile=fullfile(a(j).folder,a(j).name); break
  end
 end
 assert(~isempty(volFile),'No hay volumetrico nominal dn=.026 shrink=0. Indique ruta.');
end
if nargin<2||isempty(opts), opts=struct(); end
if ~isfield(opts,'padding'), opts.padding=256; end
if ~isfield(opts,'figures'), opts.figures=true; end
V=load(volFile); assert(V.nominalOnly); M=load(V.multFile); G=load(V.stepFile);
B=load(fullfile(V.abDir,'aberraciones.mat'),'matFile','stepFile');
s=load(B.matFile,'lambda','W','N','dx','D','eyeDist','theta','x','xv','T','Te','phi','pupilRadius','capture','score1');
for c={'lambda','W','N','dx','D','eyeDist','theta','x','pupilRadius'}
 f=c{1}; assert(isequaln(s.(f),G.(f)),['Incompatible: ' f]);
end
assert(G.curvedValid && G.nominalOnly && V.lambda==s.lambda && V.theta==s.theta);
assert(isequaln(G.thickness_m,M.thickness_m));
N=s.N; dx=s.dx; k=2*pi/s.lambda; x=s.x; [X,Y]=meshgrid(x); r2=X.^2+Y.^2;
A=abs(X)<s.W/2 & abs(Y)<s.W/2; U=A.*exp(1i*s.phi); power=sum(abs(U(:)).^2);
pupil=r2<=s.pupilRadius^2; idx=find(abs(x)<=s.pupilRadius);
L=ceil((N+numel(idx)-1)/128)*128; dif=(idx(1)-N):(idx(end)-1);
assert(dx*max(abs(dif*dx))/(s.lambda*s.eyeDist)<.5);
ker=zeros(1,L); ker(mod(dif,L)+1)=exp(1i*k*(dif*dx).^2/(2*s.eyeDist));
f=fft(ker); H=dx^2/(1i*s.lambda*s.eyeDist)*(f.'*f);
D=s.D+s.eyeDist; te=sqrt(max(s.Te,0)); te=te/norm(te(:)); target=s.Te/max(s.Te(:)); roi=target>.05;
depths=1.4:.05:2.6; fine=1.9:.005:2.1;
% Flat central slab path from mid-film to air. Uniform Fresnel/Bragg flux factor
% from V applied ONCE. Incident plane wave: walkoff shifts rays, not uniform
% envelope; its carrier and central constant phase are removed analytically.
b=V.budget(string(V.budget.config)=="integrado_activo",:); assert(height(b)==1);
F=b.factor_vol; assert(F>0 && F<=1);
ng=M.opts.nGlass; nf=M.opts.nFilm; dg=G.thickness_m(3); df=V.opts.d*(1-V.opts.shrink)/2;
assert(M.opts.nAir==1 && abs(M.opts.alphaFilm)<eps && abs(M.opts.alphaGlass)<eps,'Modelo nominal transparente requerido.');
% Angular spectrum, exact propagating kz for outgoing BASEBAND in glass/film.
% Piston removed by stable rationalized sqrt difference. Padding/crop loss
% tracked explicitly; no renormalization to hide aperture truncation.
assert(opts.padding>=0 && mod(opts.padding,2)==0);
P=N+opts.padding; j=opts.padding/2+(1:N); fx=ifftshift((-P/2:P/2-1)/(P*dx));
q2=(2*pi*fx).^2+(2*pi*fx.').^2;
assert(max(q2(:))<(k*min(ng,nf))^2);
phase=-dg*q2./(sqrt((k*ng)^2-q2)+k*ng)-df*q2./(sqrt((k*nf)^2-q2)+k*nf);
J=exp(1i*phase); clear q2 phase
% Inverse propagated target gives phase-only approximation on active aperture.
[back,~]=slab(U,conj(J)); Ub=A.*exp(1i*angle(back)); clear back
% Conformal thin-screen phase approximation: parallel interfaces displaced
% together by h, external normal components yield same STEP phase factor.
% No claim that actual embedded interface has identical h or constant gap.
Hd=G.Hessian; hq=.5*(Hd(1,1)*X.^2+2*Hd(1,2)*X.*Y+Hd(2,2)*Y.^2);
dq=-k*(1+cos(s.theta))*hq; delta=G.delta;
keys={'plano_referencia','integrado_sin_comp','integrado_cuadratico','integrado_STEP','integrado_STEP_precomp'};
rows=cell(5,11); axial=zeros(5,numel(depths)); axialFine=zeros(5,numel(fine)); images=struct();
ixp=find(abs(s.lambda*D/s.W*(-N/2:N/2-1))<=.03); iyp=find(abs(s.lambda*D/s.W*(-N/2:N/2-1))<=.015);
for i=1:5
 switch i
  case 1, air=U; loss=0; factor=1;
  case 2, [air,loss]=slab(U.*exp(1i*delta),J); factor=F;
  case 3, [air,loss]=slab(U.*exp(1i*(delta-dq)),J); factor=F;
  case 4, [air,loss]=slab(U,J); factor=F;
  case 5, [air,loss]=slab(Ub,J); factor=F;
 end
 pad=zeros(L,'like',air); pad(1:N,1:N)=air; p=ifft2(fft2(pad).*H); clear pad
 e=zeros(N,'like',air); e(idx,idx)=p(idx,idx); e=e.*pupil; clear p air
 cap=sum(abs(e(:)).^2)/power;
 amp=amplitude(e,D); I=amp.^2; score=sum(amp(:).*te(:))/max(norm(amp(:)),eps);
 si=sum(I(:).*target(:))/max(norm(I(:))*norm(target(:)),eps); frac=sum(I(roi))/max(sum(I(:)),eps); util=sum(I(roi))/power;
 assert(abs(util-cap*frac)<1e-10 && cap<=1+1e-6);
 if i==1, assert(abs(cap-s.capture)<1e-7 && abs(score-s.score1)<1e-7,'Referencia plana no reproducida'); end
 images.(keys{i})=factor*I(iyp,ixp)/power;
 for iz=1:numel(depths), axial(i,iz)=atDepth(e,depths(iz)); end
 for iz=1:numel(fine), axialFine(i,iz)=atDepth(e,fine(iz)); end
 [~,ip]=max(axial(i,:)); [~,jp]=max(axialFine(i,:)); peak=depths(ip); peakFine=fine(jp);
 if jp==1||jp==numel(fine)||peak<fine(1)||peak>fine(end), peakFine=NaN; end
 rows(i,:)={keys{i},factor,100*cap,score,si,100*frac,100*cap*factor,100*util*factor,peak,peakFine,100*loss};
 fprintf('%s | similitud %.6f | energia util incidente %.5f %% | pico %.3f m | perdida recorte %.5g %%\n',keys{i},score,100*util*factor,peak,100*loss);
end
metrics=cell2table(rows,'VariableNames',{'Caso','FactorVol','Captura_escalar_pct','Similitud','SimilitudIntensidad','ROI_pct','Captura_incidente_pct','EnergiaUtil_incidente_pct','Pico_m','PicoFino_m','Recorte_pct'});
phiCompIntegrada=angle(exp(1i*(angle(Ub)-delta))); phiCompSTEP=angle(exp(1i*(s.phi-delta)));
Q=struct('metrics',metrics,'depths',depths,'fine',fine,'axial',axial,'axialFine',axialFine,'images',images,'volFile',volFile,'stepFile',V.stepFile,'matFile',B.matFile,'lambda',s.lambda,'x',x,'center',G.center,'R',G.R,'glass_m',dg,'halfFilm_m',df,'walkoff_mm',b.walkoff_in_mm,'factorVol',F,'opts',opts,'phiCompIntegrada',phiCompIntegrada,'phiCompSTEP',phiCompSTEP,'nominalOnly',true,'model','parallel slab angular spectrum + conformal STEP thin screen + central Bragg power; fixed observer; no curved-interface ray tracing');
out=fullfile(root,['resultados_Propagacion_Integrada_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out); Q.out=out;
writetable(metrics,fullfile(out,'metricas_integradas.csv')); save(fullfile(out,'propagacion_integrada.mat'),'-struct','Q','-v7.3');
if opts.figures
 f=figure('Color','w'); tiledlayout(2,3); lim=max(images.plano_referencia(:)); xv=s.lambda*D/s.W*(-N/2:N/2-1);
 for i=1:5, nexttile; imagesc(xv(ixp)*1e3,xv(iyp)*1e3,images.(keys{i})); axis image xy; clim([0 lim]); title(keys{i},'Interpreter','none'); xlabel('mm'); ylabel('mm'); end
 colormap gray; exportgraphics(f,fullfile(out,'A_reconstrucciones.png'),'Resolution',200);
 f=figure('Color','w'); plot(depths,axial','LineWidth',1.3); hold on; xline(2,'--'); grid on; xlabel('Distancia desde ojo (m)'); ylabel('Similitud amplitud'); legend(keys,'Interpreter','none'); exportgraphics(f,fullfile(out,'B_profundidad.png'),'Resolution',200);
 f=figure('Color','w'); bar(categorical(keys,keys),[metrics.Captura_incidente_pct metrics.EnergiaUtil_incidente_pct]); ylabel('Potencia incidente (%)'); legend('Pupila','ROI'); grid on; exportgraphics(f,fullfile(out,'C_energia.png'),'Resolution',200);
end
disp(metrics); fprintf('Resultados: %s\nModelo aproximado: no verifica fabricacion ni propagacion por interfaces curvas.\n',out);
    function [v,loss]=slab(u,jj)
        pad=zeros(P,'like',u); pad(j,j)=u; w=ifft2(fft2(pad).*jj); v=w(j,j);
        assert(abs(sum(abs(w(:)).^2)/sum(abs(u(:)).^2)-1)<1e-10,'ASM no unitario');
        loss=max(0,1-sum(abs(v(:)).^2)/sum(abs(u(:)).^2));
    end
    function a=amplitude(e,z)
        a=abs(fftshift(ifft2(ifftshift(e.*exp(-1i*k*r2/(2*z)))))*N);
    end
    function c=atDepth(e,z)
        xx=(-N/2:N/2-1)*s.lambda*z/s.W; [xx,yy]=meshgrid(xx);
        t=sqrt(max(0,interp2(s.xv,s.xv,s.T,xx,yy,'linear',0))); a=amplitude(e,z);
        c=sum(a(:).*t(:))/max(norm(a(:))*norm(t(:)),eps);
    end
end
