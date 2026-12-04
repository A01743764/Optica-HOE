function out=HOE_Final_R1(cadFile,logoFile,normalFlip,outputRoot,tipoDatos)
% Simulacion escalar del HOE de 50 mm. El STL original se lee en mm.
% El signo -1 orienta hacia abajo y hacia +X en el STL local de Vitro.
% Usar +1 si el montaje confirma que el habitaculo esta del otro lado.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(cadFile), cadFile=fullfile(root,'parabrisas.stl'); end
if nargin<2 || isempty(logoFile), logoFile=fullfile(root,'logo.png'); end
if nargin<3, normalFlip=-1; end
assert(exist(logoFile,'file')==2,'Falta el PNG original del logo: %s',logoFile);
if nargin<4 || isempty(outputRoot), outputRoot=fullfile(root,'resultados_Final_R1'); end
if nargin<5 || isempty(tipoDatos), tipoDatos='CAD suministrado; campos numericos simulados'; end
out=simular(outputRoot,cadFile,logoFile,normalFlip,tipoDatos);
matFile=fullfile(out,'datos_HOE.mat');
visualizar_HOE_Final(matFile,cadFile,out);
hoe_final_resultados('publicar',out);
fprintf('Resultados completos en %s\n',out);
end

function out=simular(outputRoot,cadFile,logoFile,normalFlip,tipoDatos)
% Ajustar antes de las FFT. El ajuste se valida con el CAD en la visualizacion.
logoMM=50;
lambda=532e-9; W=0.020; N=2048;
D=1.4; eyeDist=0.6; pupilRadius=0.0025; theta=30*pi/180;
seed=7; iterConv=40; iterOpt=40;
[Vcad,faces,cadSHA]=hoe_final_geometria('leer',cadFile);
[R,center,coeff,radius,fitRMS,qfit]=hoe_final_geometria('ajustar',Vcad,faces,W,normalFlip);
clear Vcad faces
g=hoe_final_geometria('sistema',R,center,eyeDist,D,theta);
origen='RFinal.1';
[~,cadName,cadExt]=fileparts(cadFile); cadEntrada=[cadName cadExt];
[~,logoName,logoExt]=fileparts(logoFile); logoEntrada=[logoName logoExt];
fprintf('CAD: %d puntos de ajuste, radio %.1f mm, RMS %.2f um.\n',size(qfit,1),radius*1e3,fitRMS*1e6);
warning('HOE:Habitaculo','Lado interior supuesto por normalFlip=%+d; confirmar con el montaje.',normalFlip);
%% 1. Parametros fisicos y malla numerica
k=2*pi/lambda;
dx=W/N; x=(-N/2:N/2-1)*dx; [X,Y]=meshgrid(x);
% +z local hacia el ojo; imagen virtual z=-D. Incidencia hacia -z.
% Portadora oblicua se trata analiticamente, no se muestrea en la FFT.

% Fresnel escalado unitario desde HOE hasta plano virtual (-D).
dv=lambda*D/W; xv=(-N/2:N/2-1)*dv; [XV,YV]=meshgrid(xv);
C1=exp(-1i*k*(X.^2+Y.^2)/(2*D));
C2=exp(-1i*k*(XV.^2+YV.^2)/(2*D));
F=@(u) C2.*(fftshift(ifft2(ifftshift(C1.*u)))*N);
B=@(u) conj(C1).*(fftshift(fft2(ifftshift(conj(C2).*u)))/N);
A=double(abs(X)<W/2 & abs(Y)<W/2);
%% 2. Imagen objetivo (mismo procesamiento que R3)
[im,map,alpha]=imread(logoFile);
if ~isempty(map), im=reshape(map(double(im)+1,:),[size(im,1),size(im,2),3]); end
if isinteger(im), im=double(im)/double(intmax(class(im))); else, im=double(im); end
if size(im,3)>1, im=mean(im(:,:,1:3),3); end
if ~isempty(alpha), im=im.*(double(alpha)/max(1,max(double(alpha(:))))); end
assert(max(im(:))>0,'Logo vacio.');
% Recortar margenes negros para que ancho solicitado sea el ancho del contenido.
mask=im>0.05*max(im(:)); im=im(any(mask,2),any(mask,1));
assert(all(size(im)>=2),'Logo demasiado pequeno.');
% Mantener proporcion: ancho objetivo de 50 mm, centrado.
logoW=logoMM/1000; assert(logoW<=0.75*N*dv,'Plano virtual insuficiente.'); logoH=logoW*size(im,1)/size(im,2);
assert(logoH<=0.75*N*dv,'El logo no cabe en el plano virtual con el ancho fijado.');
% interp2 requiere imagen de al menos 2x2.
T=interp2(linspace(-logoW/2,logoW/2,size(im,2)), ...
    linspace(-logoH/2,logoH/2,size(im,1)),flipud(im),XV,YV,'nearest',0);
T=max(T,0); T=T/max(T(:)); target=sqrt(T); target=target*norm(A(:))/norm(target(:));
%% 3. Propagacion de Fresnel entre HOE, pupila y plano virtual
% Se calcula solamente el campo necesario para el ojo; el adjunto
% permite devolver la informacion de la imagen al plano del holograma.
pidx=find(abs(x)<=pupilRadius);
M=ceil((N+numel(pidx)-1)/128)*128;
dif=(pidx(1)-N):(pidx(end)-1);
assert(dx*max(abs(dif*dx))/(lambda*eyeDist)<0.5,'Muestreo Fresnel insuficiente.');
kernel=zeros(1,M);
kernel(mod(dif,M)+1)=exp(1i*k*(dif*dx).^2/(2*eyeDist));
kf=fft(kernel);
Hprop=(dx^2/(1i*lambda*eyeDist))*(kf.'*kf);
clear kernel kf
pupil=double(X.^2+Y.^2<=pupilRadius^2);
De=D+eyeDist; dve=lambda*De/W; xe=(-N/2:N/2-1)*dve; [XE,YE]=meshgrid(xe);
Ceye=exp(-1i*k*(X.^2+Y.^2)/(2*De));
Ceout=exp(-1i*k*(XE.^2+YE.^2)/(2*De));
Fe=@(u) Ceout.*(fftshift(ifft2(ifftshift(Ceye.*u)))*N);
Be=@(u) conj(Ceye).*(fftshift(fft2(ifftshift(conj(Ceout).*u)))/N);
P=@(u) pupilProp(u,Hprop,pidx,M,N,false);
Pt=@(u) pupilProp(u,Hprop,pidx,M,N,true);
L=@(u) Fe(pupil.*P(u));
Lt=@(v) Pt(pupil.*Be(v));
Te=interp2(xv,xv,T,XE,YE,'linear',0);
te=sqrt(max(Te,0)); te=te/norm(te(:));
% Comprobar adjunto antes de optimizar (identidad de producto interno).
rng(seed,'twister'); a=A.*exp(2i*pi*rand(N)); b=exp(2i*pi*rand(N));
la=L(a); lb=Lt(b); lhs=sum(conj(la(:)).*b(:)); rhs=sum(conj(a(:)).*lb(:));
adjErr=abs(lhs-rhs)/max([abs(lhs),abs(rhs),eps]);
assert(adjErr<1e-8,'Fallo prueba de adjunto.');
clear a b la lb
%% 4. Diseno de fase: Gerchberg-Saxton y optimizacion con pupila
rng(seed,'twister'); U=A.*exp(2i*pi*rand(N)); err=zeros(iterConv,1);
for it=1:iterConv
    if mod(it,10)==0, fprintf('Diseno convencional %d/40\n',it); end
    V=F(U); err(it)=norm(abs(V(:))-target(:))/norm(target(:));
    U=A.*exp(1i*angle(B(target.*exp(1i*angle(V)))));
end
U0=U; Ve0=L(U0); eye0=pupil.*P(U0);
capture0=sum(abs(eye0(:)).^2)/sum(abs(U0(:)).^2);
score0=scoreAmplitude(Ve0,te);
% Optimizacion por gradiente proyectado: maximizar solapamiento de
% amplitud absoluto, normalizado por potencia emitida (constante).
% Esto favorece tanto captura como fidelidad, no solo una imagen normalizada.
% Regularizacion opcional: mantener reconstruccion desde apertura completa.
weightHOE=0.15; th=target/norm(target(:));
history=zeros(iterOpt,3); best=U; bestScore=-inf;
for it=1:iterOpt
    if mod(it,10)==0, fprintf('Optimizacion con pupila %d/40\n',it); end
    v=L(U); vh=F(U);
    s=sum(te(:).*abs(v(:))); sh=sum(th(:).*abs(vh(:)));
    objective=(s^2+weightHOE*sh^2)/sum(abs(U(:)).^2);
    if objective>bestScore, bestScore=objective; best=U; end
    g=Lt(s*te.*exp(1i*angle(v)))+weightHOE*B(sh*th.*exp(1i*angle(vh)));
    U=A.*exp(1i*angle(g+0.1*U));
    history(it,:)=[objective,scoreAmplitude(v,te),sum(abs(v(:)).^2)/sum(abs(U(:)).^2)];
end
v=L(U); vh=F(U); s=sum(te(:).*abs(v(:))); sh=sum(th(:).*abs(vh(:)));
if (s^2+weightHOE*sh^2)/sum(abs(U(:)).^2)>bestScore, best=U; end
U=best; phi=angle(U); V=F(U); I=abs(V).^2; I=I/max(I(:));
Ueye=pupil.*P(U); capture=sum(abs(Ueye(:)).^2)/sum(abs(U(:)).^2);
Ve=Fe(Ueye); Ie=abs(Ve).^2; Ie=Ie/max(max(Ie(:)),eps);
Ie0=abs(Ve0).^2; Ie0=Ie0/max(max(Ie0(:)),eps);
score1=scoreAmplitude(Ve,te);
%% 5. Validacion de profundidad: comparar en coordenadas fisicas
depths=1.4:0.05:2.6; axial=zeros(size(depths)); axial0=axial;
for j=1:numel(depths)
    z=depths(j); zz=lambda*z/W; xxz=(-N/2:N/2-1)*zz;
    [XZ,YZ]=meshgrid(xxz);
    tz=sqrt(max(0,interp2(xv,xv,T,XZ,YZ,'linear',0)));
    tz=tz/max(norm(tz(:)),eps);
    chirp=exp(-1i*k*(X.^2+Y.^2)/(2*z));
    vz=fftshift(ifft2(ifftshift(Ueye.*chirp)))*N;
    vz0=fftshift(ifft2(ifftshift(eye0.*chirp)))*N;
    axial(j)=scoreAmplitude(vz,tz); axial0(j)=scoreAmplitude(vz0,tz);
end
[~,peak]=max(axial); bestDepth=depths(peak);
fprintf('Prueba adjunto: %.3g\n',adjErr);
fprintf('Captura convencional / optimizada: %.4f / %.4f %%\n',100*capture0,100*capture);
fprintf('Similitud convencional / optimizada: %.4f / %.4f\n',score0,score1);
fprintf('Profundidad de maxima similitud en barrido: %.3f m\n',bestDepth);
%% 6. Curvatura y compensacion ideal de fase
h=hoe_final_geometria('altura',coeff,radius,x);
% Salto de fase = (k_incidente - k_difractado) normal a la superficie.
delta=k*(g.ki(3)-g.ko(3))*h;
phiComp=angle(exp(1i*(phi-delta)));
phaseStep=max([max(abs(diff(delta,1,1)),[],'all'),max(abs(diff(delta,1,2)),[],'all')]);
% Compensacion ideal: phiComp+delta=phi (mod 2pi). No simular perdidas
% del caso sin compensar si el muestreo de fase no es suficiente.
curvedValid=phaseStep<=pi;
if curvedValid
    Uc=U.*exp(1i*delta); vc=L(Uc); Ic=abs(vc).^2; Ic=Ic/max(max(Ic(:)),eps);
    curvedScore=scoreAmplitude(vc,te);
    ec=pupil.*P(Uc); curvedCapture=sum(abs(ec(:)).^2)/sum(abs(U(:)).^2);
else
    Ic=[]; curvedScore=NaN; curvedCapture=NaN;
end
% Verificar que la aproximacion compensada coincide con el plano.
compResidual=norm(A.*exp(1i*(phiComp+delta))-U,'fro')/norm(U,'fro');
assert(compResidual<1e-9,'Fallo la comprobacion de fase compensada.');
fprintf('Ancho objetivo %.1f mm; apertura HOE %.1f mm\n',logoW*1000,W*1000);
fprintf('Limite geometrico sin vineteo %.2f mm\n',(W-2*pupilRadius*D/De)*De/eyeDist*1000);
fprintf('Paso fase curva %.3f rad; caso curvo cuantitativo: %d\n',phaseStep,curvedValid);
fprintf('Residuo compensacion ideal %.3g\n',compResidual);
if ~curvedValid, warning('Curvatura sin compensar submuestreada; no se reporta perdida cuantitativa.'); end

%% 7. Guardar datos antes de abrir graficos
out=hoe_final_resultados('crear',outputRoot);
save(fullfile(out,'datos_HOE.mat'),'lambda','W','N','dx','D','eyeDist','theta','logoW','logoH','x','xv','xe','T','Te','phi','phiComp','I','Ie','Ie0','err','history','capture0','capture','score0','score1','depths','axial','axial0','bestDepth','adjErr','R','center','phaseStep','curvedValid','curvedScore','curvedCapture','compResidual','coeff','radius','fitRMS','qfit','h','Ic','pupilRadius','cadSHA','normalFlip','origen','seed','iterConv','iterOpt','tipoDatos','cadEntrada','logoEntrada');
hoe_final_resultados('resumen',out,load(fullfile(out,'datos_HOE.mat'), ...
    'origen','tipoDatos','cadEntrada','logoEntrada','normalFlip','lambda','theta','N','W','pupilRadius','D','eyeDist','logoW', ...
    'seed','iterConv','iterOpt','capture0','capture','score0','score1','bestDepth', ...
    'adjErr','fitRMS','radius','phaseStep','curvedValid','curvedCapture','curvedScore','compResidual'));
end

function v=pupilProp(u,H,idx,M,N,adjoint)
p=zeros(M,'like',u);
if adjoint
    p(idx,idx)=u(idx,idx);
    p=ifft2(fft2(p).*conj(H)); v=p(1:N,1:N);
else
    p(1:N,1:N)=u;
    p=ifft2(fft2(p).*H); v=zeros(N,'like',u); v(idx,idx)=p(idx,idx);
end
end
function s=scoreAmplitude(v,t)
a=abs(v(:)); b=t(:); s=sum(a.*b)/max(norm(a)*norm(b),eps);
end
