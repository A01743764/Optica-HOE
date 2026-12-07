function HOE_Validacion_Fresnel(N)
% HOE_VALIDACION_FRESNEL  Verificacion independiente del modelo HOE_Final.
% Ejecutar HOE_Validacion_Fresnel o HOE_Validacion_Fresnel(2560).
% No requiere STL, logo, toolboxes ni modifica los archivos del proyecto.
% Convencion exp(-i*omega*t); se omite la fase global exp(i*k*z).
% Los umbrales son propuestas de verificacion, no requisitos de Vitro.
if nargin<1, N=2048; end
assert(isscalar(N)&&isfinite(N)&&N>=2&&mod(N,2)==0,'N debe ser entero positivo par.');
lambda=532e-9; k=2*pi/lambda; W=.020; D=1.4; d=.6; De=D+d; rp=.0025;
dx=W/N; x=(-N/2:N/2-1)*dx; r2=x.^2+(x.^2).'; mid=N/2+1;
idx=find(abs(x)<=rp); M=ceil((N+numel(idx)-1)/128)*128;
dif=(idx(1)-N):(idx(end)-1); sampling=dx*max(abs(dif*dx))/(lambda*d);
assert(sampling<.5,'Muestreo Fresnel insuficiente: %.4f >= 0.5.',sampling);
out=fullfile(fileparts(mfilename('fullpath')),sprintf('resultados_Validacion_Fresnel_N%d',N));
if ~exist(out,'dir'), mkdir(out); end
fprintf('Validacion Fresnel: N=%d, dx=%.4f um, criterio P=%.4f < 0.5\n',N,dx*1e6,sampling);
rows={};
%% A. Gaussiano: operadores F y Fe originales (distancias negativas)
w0=.3e-3; zR=pi*w0^2/lambda; U=exp(-r2/w0^2); Pin=power2(U,dx);
fig=figure('Color','w','Name','A - Gaussiano');
for j=1:3
    zz=[-D,-De,d]; z=zz(j);
    if j<3
        [V,xo,raw]=scaled(U,x,z,lambda);
        rOut=xo.^2+(xo.^2).'; da=abs(xo(2)-xo(1));
        pErr=abs(power2(V,da)/Pin-1);
        rows(end+1,:)={sprintf('Gauss %g m: potencia global',z),pErr,1e-10};
        % La norma unitaria original se verifica antes de corregir unidades.
        rows(end+1,:)={sprintf('Gauss %g m: norma discreta',z),abs(sum(abs(raw(:)).^2)/sum(abs(U(:)).^2)-1),1e-10};
        clear raw
    else
        % Operador P original, solo cuadrado que contiene la pupila.
        V=pupilForward(U,x,idx,M,lambda,d); xo=x(idx); V=V(idx,idx);
        rOut=xo.^2+(xo.^2).'; da=dx;
    end
    q=1+1i*z/zR; ref=exp(-rOut/(w0^2*q))/q;
    wt=w0*abs(q); wn=width2(V,rOut);
    [ef,ep,ei]=errors(V,ref);
    rows(end+1,:)={sprintf('Gauss %g m: radio',z),abs(wn/wt-1),.01};
    rows(end+1,:)={sprintf('Gauss %g m: campo complejo',z),ef,.01};
    rows(end+1,:)={sprintf('Gauss %g m: fase RMS rad',z),ep,.02};
    rows(end+1,:)={sprintf('Gauss %g m: intensidad L2',z),ei,.02};
    if j==3
        mask=rOut<=rp^2; eta=sum(abs(V(mask)).^2)*dx^2/Pin;
        etaRef=1-exp(-2*rp^2/wt^2);
        rows(end+1,:)={'Gauss P: captura pupilar',abs(eta-etaRef),.005};
        fprintf('Captura gaussiana: %.8f (teoria %.8f)\n',eta,etaRef);
    end
    c=floor(numel(xo)/2)+1; [~,c]=min(abs(xo));
    subplot(2,3,j); plot(xo*1e3,abs(ref(c,:)).^2,'k-',xo*1e3,abs(V(c,:)).^2,'r--'); grid on; xlim(3*wt*1e3*[-1 1]); xlabel('x (mm)'); ylabel('I / I_0'); title(sprintf('z=%+.1f m; w=%.4f mm',z,wn*1e3)); legend('Analitico','Numerico');
    subplot(2,3,j+3); phaseDiff=angle(V(c,:).*conj(ref(c,:))); valid=abs(ref(c,:))>.05*max(abs(ref(c,:))); plot(xo(valid)*1e3,phaseDiff(valid)); grid on; xlabel('x (mm)'); ylabel('Error fase (rad)');
    fprintf('Gauss z=%+.1f: w teo/num %.5f / %.5f mm, error campo %.3g\n',z,wt*1e3,wn*1e3,ef);
    clear V ref rOut
end
saveas(fig,fullfile(out,'A_gaussiano.png')); clear U
%% B. Apertura circular: F original a -D, limite Fraunhofer
ap=.2e-3; U=double(r2<=(ap/2)^2); [V,xo]=scaled(U,x,-D,lambda);
rr=abs(xo); beta=k*(ap/2)*rr/D; theory=ones(size(beta)); nz=beta~=0; theory(nz)=(2*besselj(1,beta(nz))./beta(nz)).^2;
num=abs(V(mid,:)).^2; num=num/num(mid); r1=3.831705970207512*D/(k*ap/2);
sel=find(xo>0 & xo<2*r1); candidates=sel(sel>1 & sel<N); candidates=candidates(num(candidates)<=num(candidates-1)&num(candidates)<=num(candidates+1));
if isempty(candidates), rnum=NaN; else, ii=candidates(1); pp=polyfit(xo(ii-1:ii+1),num(ii-1:ii+1),2); rnum=-pp(2)/(2*pp(1)); end
roi=rr<=2*r1; airyErr=norm(num(roi)-theory(roi))/norm(theory(roi));
rows(end+1,:)={'Airy: primer minimo',abs(rnum/r1-1),.05}; rows(end+1,:)={'Airy: perfil L2',airyErr,.10};
fprintf('Airy: Fresnel number %.5g; diametro %.1f pix; minimo teo/num %.4f / %.4f mm\n',(ap/2)^2/(lambda*D),ap/dx,r1*1e3,rnum*1e3);
fig=figure('Color','w','Name','B - Airy'); subplot(1,2,1); plot(xo*1e3,theory,'k-',xo*1e3,num,'r--'); xlim(2*r1*1e3*[-1 1]); grid on; xlabel('x (mm)'); ylabel('Intensidad normalizada'); legend('Airy','Fresnel numerico'); title('Perfil central'); xline(r1*1e3,':'); xline(-r1*1e3,':');
subplot(1,2,2); ix=find(abs(xo)<=2*r1); J=abs(V(ix,ix)).^2; imagesc(xo(ix)*1e3,xo(ix)*1e3,J/max(J(:))); axis image xy; colorbar; xlabel('x (mm)'); ylabel('y (mm)'); title('Patron numerico'); saveas(fig,fullfile(out,'B_airy.png')); clear U V J
%% C. Onda divergente: fuente virtual a -D; P y Fe originales
% Envolvente suave para minimizar difraccion de borde. Fase esferica exacta
% (diferencia de camino evaluada sin cancelacion numerica).
wa=3e-3; U=exp(-r2/wa^2).*exp(1i*k*r2./(sqrt(D^2+r2)+D));
V=pupilForward(U,x,idx,M,lambda,d); xp=x(idx); rP=xp.^2+(xp.^2).'; mask=rP<=rp^2; v=V(idx,idx); clear V
% Referencia paraxial independiente de un gaussiano con curvatura inicial.
a=1/wa^2-1i*k/(2*D); q=1+2i*a*d/k; ref=exp(-a*rP/q)/q;
% Cuadratura directa de Fresnel en tres puntos: verifica indices de P
% independientemente de la convolucion FFT (sin construir otra malla 2D).
[~,cc]=min(abs(xp)); [~,jj]=min(abs(xp-rp/2));
pts=[cc cc; cc jj; jj cc]; direct=zeros(3,1); actual=direct;
for m=1:3
    iy=pts(m,1); ix=pts(m,2);
    gx=exp(1i*k*(xp(ix)-x).^2/(2*d));
    gy=exp(1i*k*(xp(iy)-x).^2/(2*d));
    direct(m)=dx^2/(1i*lambda*d)*(gy*U*gx.');
    actual(m)=v(iy,ix);
end
rows(end+1,:)={'P: cuadratura directa 3 puntos',norm(actual-direct)/norm(direct),1e-8};
[ef,ep,~]=errors(v(mask),ref(mask)); rows(end+1,:)={'Esferica P: campo complejo',ef,.02}; rows(end+1,:)={'Esferica P: fase RMS rad',ep,.03};
% Ajustar fase radial sin ambiguedad de piston: cociente de vecinos.
% Derivada de fase sobre x positivo, dentro de la pupila.
[~,c]=min(abs(xp)); line=v(c,:); xx=(xp(1:end-1)+xp(2:end))/2; g=angle(line(2:end).*conj(line(1:end-1)))/dx;
use=abs(xx)<.85*rp & abs(xx)>.1*rp; coef=xx(use).'\g(use).';
Rnum=k/coef; Rref=-k/(2*imag(a/q));
rows(end+1,:)={'Esferica: radio frente onda',abs(Rnum/Rref-1),.01};
rows(end+1,:)={'Esferica: distancia nominal',abs(Rnum/De-1),.01};
eta=sum(abs(v(mask)).^2)*dx^2/power2(U,dx); wEye=1/sqrt(real(a/q)); etaRef=1-exp(-2*rp^2/wEye^2);
rows(end+1,:)={'Esferica: captura pupilar',abs(eta-etaRef),.005};
% Barrido axial: el pixel central de Fe equivale exactamente a esta suma.
% Normalizar por amplitud pupilar evita sesgo 1/z de intensidad fisica.
zz=1.4:.01:2.6; focus=zeros(size(zz)); vp=v(mask); rrp=rP(mask);
for j=1:numel(zz)
    focus(j)=abs(sum(vp.*exp(-1i*k*rrp/(2*zz(j))))/sum(abs(vp)))^2;
end
[~,ii]=max(focus); peak=zz(ii); rows(end+1,:)={'Esferica: pico axial (m)',abs(peak-De),.02};
full=zeros(N); full(idx,idx)=v.*mask; [back,xb,raw]=scaled(full,x,-De,lambda);
% Comparar con el valor directo en De, no necesariamente en el pico.
central=abs(sum(vp.*exp(-1i*k*rrp/(2*De))))/sum(abs(vp));
centerCheck=abs(abs(raw(mid,mid))*N/sum(abs(vp))-central);
rows(end+1,:)={'Esferica Fe: centro vs suma directa',centerCheck,1e-10};
rows(end+1,:)={'Esferica Fe: potencia retropropagada',abs(power2(back,abs(xb(2)-xb(1)))/power2(full,dx)-1),1e-10};
fprintf('Esferica: radio nominal/analitico/numerico %.5f / %.5f / %.5f m; pico %.3f m\n',De,Rref,Rnum,peak);
fprintf('Esferica: captura teo/num %.6f / %.6f\n',etaRef,eta);
fig=figure('Color','w','Name','C - Fuente virtual');
subplot(2,2,1); plot(xx(use)*1e3,g(use),'b.',xx(use)*1e3,k*xx(use)/Rref,'k-'); grid on; xlabel('x (mm)'); ylabel('Gradiente de fase (rad/m)'); legend('Numerico','Analitico'); title('Curvatura del frente de onda');
subplot(2,2,2); plot(zz,focus,'LineWidth',1.5); xline(De,':'); grid on; xlabel('Distancia desde pupila (m)'); ylabel('Coherencia axial'); title(sprintf('Pico %.2f m',peak));
subplot(2,2,3); ix=find(abs(xb)<=1.5e-3); J=abs(back(ix,ix)).^2; imagesc(xb(ix)*1e3,xb(ix)*1e3,J/max(J(:))); axis image xy; colorbar; xlabel('x (mm)'); ylabel('y (mm)'); title('Punto virtual reconstruido');
subplot(2,2,4); plot(xp*1e3,abs(ref(c,:)).^2,'k-',xp*1e3,abs(v(c,:)).^2,'r--'); grid on; xlabel('x (mm)'); ylabel('Intensidad'); legend('Analitico','Numerico'); title('Campo antes de recorte circular');
saveas(fig,fullfile(out,'C_esferica.png')); clear back raw full U v ref J
%% D. Adjunto del operador P y L, con las mismas normalizaciones originales.
% Usar campos aleatorios complejos independientes; no optimizar ningun HOE.
rng(7); u=exp(2i*pi*rand(N)); b=exp(2i*pi*rand(N));
pu=pupilForward(u,x,idx,M,lambda,d); H=kernelP(x,idx,M,lambda,d);
pupil=double(r2<=rp^2); pu=pupil.*pu;
[~,~,lu]=scaled(pu,x,-De,lambda); clear pu
% Adjunto de Fe original (no del campo con unidades fisicas).
dve=lambda*De/W; xe=(-N/2:N/2-1)*dve;
Ceye=exp(-1i*k*r2/(2*De)); Ceout=exp(-1i*k*(xe.^2+(xe.^2).')/(2*De));
be=conj(Ceye).*fftshift(fft2(ifftshift(conj(Ceout).*b)))/N;
lt=pupilPropOriginal(pupil.*be,H,idx,M,N,true);
lhs=sum(conj(lu(:)).*b(:)); rhs=sum(conj(u(:)).*lt(:)); adjErr=abs(lhs-rhs)/max([abs(lhs),abs(rhs),eps]);
rows(end+1,:)={'Adjunto compuesto L',adjErr,1e-8}; clear u b lu lt H be Ceye Ceout pupil
%% Resultados y criterios
Test=rows(:,1); Error=cell2mat(rows(:,2)); Limite=cell2mat(rows(:,3)); Pasa=isfinite(Error)&Error<=Limite;
results=table(Test,Error,Limite,Pasa); disp(results);
writetable(results,fullfile(out,'metricas.csv'));
save(fullfile(out,'validacion.mat'),'results','N','dx','lambda','W','D','d','De','rp','sampling','zz','focus','peak','Rnum','Rref','r1','rnum','adjErr');
fprintf('%d/%d criterios satisfechos. Resultados: %s\n',nnz(Pasa),height(results),out);
if ~all(Pasa), warning('Hay pruebas fuera de tolerancia; revisar antes de usar el modelo.'); end
end

function [V,xo,raw]=scaled(U,x,z,lambda)
% F / Fe de HOE_Final para z negativo. Extension positiva para referencia.
N=numel(x); dx=x(2)-x(1); W=N*dx; dout=lambda*abs(z)/W;
xo=(-N/2:N/2-1)*dout; k=2*pi/lambda;
C1=exp(1i*k*(x.^2+(x.^2).')/(2*z)); C2=exp(1i*k*(xo.^2+(xo.^2).')/(2*z));
if z<0
    raw=C2.*(fftshift(ifft2(ifftshift(C1.*U)))*N);
else
    raw=C2.*(fftshift(fft2(ifftshift(C1.*U)))/N);
end
% Recuperar amplitud fisica (sin piston exp(ikz)); el original es unitario
% en norma discreta y no incluye este factor, irrelevante para similitud.
V=raw*(dx/dout)/(1i*sign(z));
end
function H=kernelP(x,idx,M,lambda,d)
N=numel(x); dx=x(2)-x(1); k=2*pi/lambda;
dif=(idx(1)-N):(idx(end)-1); kernel=zeros(1,M);
kernel(mod(dif,M)+1)=exp(1i*k*(dif*dx).^2/(2*d)); kf=fft(kernel);
H=(dx^2/(1i*lambda*d))*(kf.'*kf);
end
function V=pupilForward(U,x,idx,M,lambda,d)
H=kernelP(x,idx,M,lambda,d); V=pupilPropOriginal(U,H,idx,M,numel(x),false);
end
function v=pupilPropOriginal(u,H,idx,M,N,adjoint)
% Copia del operador auxiliar de HOE_Final.m.
p=zeros(M,'like',u);
if adjoint
    p(idx,idx)=u(idx,idx);
    p=ifft2(fft2(p).*conj(H)); v=p(1:N,1:N);
else
    p(1:N,1:N)=u;
    p=ifft2(fft2(p).*H); v=zeros(N,'like',u); v(idx,idx)=p(idx,idx);
end
end
function p=power2(U,dx)
p=sum(abs(U(:)).^2)*dx^2;
end
function w=width2(U,r2)
I=abs(U).^2; w=sqrt(2*sum(I(:).*r2(:))/sum(I(:)));
end
function [ef,ep,ei]=errors(V,ref)
% Sin ajustar amplitud ni fase: la referencia usa la misma convencion.
ef=norm(V(:)-ref(:))/norm(ref(:)); I=abs(V(:)).^2; Ir=abs(ref(:)).^2;
ei=norm(I-Ir)/norm(Ir); use=Ir>.0025*max(Ir);
ph=angle(V(use).*conj(ref(use))); weights=Ir(use);
ep=sqrt(sum(weights.*ph.^2)/sum(weights));
end
