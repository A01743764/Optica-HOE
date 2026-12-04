function out=visualizar_HOE_Final(matFile,cadFile,out)
% Regenerar las once figuras desde el MAT y el STL, sin ejecutar las FFT.
% visualizar_HOE_Final('ruta/datos_HOE.mat','ruta/parabrisas.stl')
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(matFile)
    matFile=fullfile(root,'resultados_Final_R1','ultima_ejecucion','datos_HOE.mat');
end
if nargin<2 || isempty(cadFile), cadFile=fullfile(root,'parabrisas.stl'); end
if nargin<3 || isempty(out), out=fullfile(fileparts(matFile),'figuras_Final_R1'); end
assert(exist(matFile,'file')==2,'Falta el archivo MAT: %s',matFile);
[ok,msg]=mkdir(out);
assert(ok,'%s',msg);
try
    s=load(matFile);
    [V,F,s]=validarDatos(s,matFile,cadFile);
    g=hoe_final_geometria('sistema',s.R,s.center,s.eyeDist,s.D,s.theta);
    if size(F,1)>8000, [F,V]=reducepatch(F,V,8000); end
catch ex
    hoe_final_resultados('registrar',out,['Visualizacion interrumpida: ' ex.message]);
    rethrow(ex);
end
nombres={'01_reconstruccion','02_comparacion_optica','03_fase_HOE', ...
    '04_profundidad_virtual','05_optimizacion','06_curvatura_CAD', ...
    '07_prototipo_isometrico','08_prototipo_lateral','09_vista_conductor', ...
    '10_geometria_alambre','11_logo_observado'};
titulos={'Reconstrucción holográfica','Comparación óptica','Fase del HOE', ...
    'Profundidad virtual','Optimización holográfica','Curvatura local del CAD', ...
    'Prototipo HOE · Vista isométrica','Prototipo HOE · Vista lateral', ...
    'Vista desde el conductor · Geometría','Prototipo HOE · Vista en alambre', ...
    'Logo reconstruido desde la pupila'};
errores={};
for j=1:numel(nombres)
    try
        dibujar(s,g,V,F,j,titulos{j},fullfile(out,nombres{j}));
    catch ex
        detalle=sprintf('%s: %s',nombres{j},ex.message);
        errores{end+1}=detalle; %#ok<AGROW>
        hoe_final_resultados('registrar',out,detalle);
    end
end
assert(isempty(errores),'Exportacion incompleta en %s:\n%s',out,strjoin(errores,newline));
hoe_final_resultados('registrar',out,sprintf('11 figuras exportadas. Geometria: %s.',s.estadoCAD));
fprintf('Figuras guardadas en %s\n',out);
end

function [V,F,s]=validarDatos(s,matFile,cadFile)
campos={'lambda','W','D','eyeDist','theta','logoW','logoH','x','xv','xe','T','Te', ...
    'I','Ie','Ie0','phi','phiComp','err','history','capture0','capture', ...
    'score0','score1','curvedScore','curvedCapture','depths','axial','axial0','bestDepth','R','center','phaseStep','curvedValid'};
faltan=campos(~isfield(s,campos));
assert(isempty(faltan),'En %s faltan las variables: %s.',matFile,strjoin(faltan,', '));
s.center=reshape(s.center,1,3);
s.x=s.x(:).'; s.xv=s.xv(:).'; s.xe=s.xe(:).';
[V,F,sha]=hoe_final_geometria('leer',cadFile);
if isfield(s,'cadSHA')
    assert(strcmp(s.cadSHA,sha),'El STL no coincide con el archivo original registrado en %s.',matFile);
    requeridos={'h','radius','fitRMS','Ic','curvedScore','curvedCapture','normalFlip'};
    faltan=requeridos(~isfield(s,requeridos));
    assert(isempty(faltan),'En %s faltan las variables: %s.',matFile,strjoin(faltan,', '));
    s.estadoCAD=sprintf('Habitáculo supuesto con normalFlip = %+d',s.normalFlip);
else
    % R3 no guardaba la huella del STL, la altura ni la intensidad curva.
    % Comprobar origen, base y fase contra el mismo CAD en la orientacion historica.
    [R0,c,coeff,r,s.fitRMS]=hoe_final_geometria('ajustar',V,F,s.W,+1);
    assert(norm(s.R-R0,'fro')<1e-8 && norm(s.center-c)<1e-8, ...
        'El STL no reproduce la base historica de %s. Usa el CAD original de esa ejecucion.',matFile);
    s.radius=r;
    s.h=hoe_final_geometria('altura',coeff,r,s.x);
    delta=-(2*pi/s.lambda)*(1+cos(s.theta))*s.h;
    paso=max(max(max(abs(diff(delta,1,1)))),max(max(abs(diff(delta,1,2)))));
    interior=abs(s.x)<s.W/2;
    residual=angle(exp(1i*(s.phiComp(interior,interior)+delta(interior,interior)-s.phi(interior,interior))));
    assert(max(abs(residual(:)))<1e-5 && abs(paso-s.phaseStep)<1e-5, ...
        'El ajuste del STL no reproduce la fase guardada en %s. Usa el CAD original de esa ejecucion.',matFile);
    if ~isfield(s,'Ic'), s.Ic=[]; end
    s.estadoCAD='Orientación histórica del MAT';
end
end

function dibujar(s,g,V,F,num,nombre,archivo)
ink=[.12 .16 .22]; azul=[.05 .32 .64]; naranja=[.76 .29 .06]; verde=[.07 .43 .30];
fig=figure('Visible','off','Color','w','Name',nombre,'Units','pixels', ...
    'Position',[50 50 1280 720],'InvertHardcopy','off','NumberTitle','off');
cerrar=onCleanup(@() close(fig));
if isprop(fig,'Theme'), fig.Theme='light'; end
fig.Color='w';
switch num
    case 1
        ax=panel(fig,[.07 .17 .39 .65]);
        imagen(ax,s.xv,s.I,s,'Apertura completa del HOE',.5);
        ax=panel(fig,[.54 .17 .39 .65]);
        imagen(ax,s.xe,s.Ie,s,'Campo captado por la pupila',.5);
        encabezado(fig,'Reconstrucción holográfica',sprintf('Logo de %.0f mm · Longitud de onda %.0f nm · Gamma 0.5',s.logoW*1e3,s.lambda*1e9));
    case 2
        ax=panel(fig,[.06 .20 .25 .56]);
        imagen(ax,s.xe,s.Te,s,'Objetivo',.5);
        ax=panel(fig,[.375 .20 .25 .56]);
        imagen(ax,s.xe,s.Ie0,s,'Convencional',.5);
        ax=panel(fig,[.69 .20 .25 .56]);
        imagen(ax,s.xe,s.Ie,s,'Optimizado',.5);
        encabezado(fig,'Comparación desde la pupila',sprintf(['Captura %.2f %% / %.2f %%    |    ' ...
            'Similitud de amplitud %.3f / %.3f    |    Gamma 0.5'],100*s.capture0,100*s.capture,s.score0,s.score1));
    case 3
        ax=panel(fig,[.08 .16 .35 .68]); fase(ax,s.x,s.phi,'Fase plana');
        ax=panel(fig,[.56 .16 .35 .68]); fase(ax,s.x,s.phiComp,'Fase compensada');
        encabezado(fig,'Fase del HOE','Patrones envueltos en el intervalo de −π a π');
    case 4
        ax=panel(fig,[.14 .18 .73 .65]); hold(ax,'on');
        a=plot(ax,s.depths,s.axial0,'--','Color',naranja);
        b=plot(ax,s.depths,s.axial,'Color',azul);
        plot(ax,s.bestDepth,max(s.axial),'o','Color',azul,'MarkerFaceColor',azul,'MarkerSize',8);
        c=plot(ax,[s.D+s.eyeDist s.D+s.eyeDist],ylim(ax),':','Color',ink);
        xlim(ax,[min(s.depths) max(s.depths)]); grid(ax,'on');
        xlabel(ax,'Distancia desde el ojo (m)'); ylabel(ax,'Similitud de amplitud');
        leyenda(ax,[a b c],{'Convencional','Optimizado','Distancia objetivo'},'best');
        encabezado(fig,'Profundidad virtual',sprintf('Máxima similitud a %.2f m del ojo',s.bestDepth));
    case 5
        ax=panel(fig,[.12 .18 .31 .64]);
        plot(ax,1:numel(s.err),s.err,'Color',naranja); grid(ax,'on');
        xlabel(ax,'Iteración'); ylabel(ax,'Error relativo de amplitud'); title(ax,'Gerchberg–Saxton');
        ax=panel(fig,[.57 .18 .31 .64]); hold(ax,'on'); grid(ax,'on');
        a=plot(ax,s.history(:,1),'Color',azul);
        b=plot(ax,s.history(:,2),'--','Color',verde);
        c=plot(ax,s.history(:,3),':','Color',naranja);
        xlabel(ax,'Iteración'); ylabel(ax,'Valor adimensional'); title(ax,'Optimización con pupila');
        leyenda(ax,[a b c],{'Función objetivo','Similitud','Captura relativa'},'best');
        encabezado(fig,'Convergencia de la optimización','Diseño convencional y optimización de fase con pupila');
    case 6
        ax=panel(fig,[.08 .18 .35 .62]);
        ids=1:max(1,floor(numel(s.x)/64)):numel(s.x);
        surf(ax,s.x(ids)*1e3,s.x(ids)*1e3,s.h(ids,ids)*1e6,'EdgeColor','none');
        colormap(ax,parula(256)); barra(ax,'Altura (µm)');
        view(ax,-35,30); grid(ax,'on');
        xlabel(ax,'x local (mm)'); ylabel(ax,'y local (mm)'); zlabel(ax,'Altura (µm)');
        title(ax,sprintf('Ajuste de radio %.0f mm · RMS %.2f µm',s.radius*1e3,s.fitRMS*1e6));
        ax=panel(fig,[.56 .18 .37 .62]);
        if s.curvedValid && ~isempty(s.Ic)
            imagen(ax,s.xe,s.Ic,s,'Vidrio curvo sin compensación');
            encabezadoCurvo=annotation(fig,'textbox',[.56 .095 .37 .038], ...
                'String',sprintf('Captura %.2f %% · Similitud %.3f',100*s.curvedCapture,s.curvedScore), ...
                'LineStyle','none','FontName','Arial','FontSize',13,'Color',ink, ...
                'HorizontalAlignment','center','Interpreter','none');
            encabezadoCurvo.VerticalAlignment='middle';
        else
            axis(ax,'off');
            if s.curvedValid
                aviso={sprintf('Captura %.2f %% · Similitud %.3f',100*s.curvedCapture,s.curvedScore), ...
                    'El MAT histórico no guarda la intensidad sin compensar.'};
            else
                aviso={'Fase de curvatura submuestreada', ...
                    'Se omite la reconstrucción sin compensar.'};
            end
            text(ax,.5,.53,aviso,'Color',ink,'HorizontalAlignment','center', ...
                'FontSize',14,'FontName','Arial','Interpreter','none');
        end
        encabezado(fig,'Curvatura local del CAD',sprintf('Paso máximo de fase %.2f rad · Límite π rad',s.phaseStep));
    case {7,8,9,10}
        ax=panel(fig,[.075 .24 .85 .60]);
        escena(ax,s,g,V,F,num,azul,naranja,verde,ink);
        encabezado(fig,nombre,s.estadoCAD);
    case 11
        ax=panel(fig,[.14 .14 .72 .68]);
        imagen(ax,s.xe,s.Ie,s,'Intensidad normalizada · Gamma 0.5',.5);
        encabezado(fig,'Logo reconstruido desde la pupila',sprintf(['Plano a %.2f m del ojo · ' ...
            'Ancho objetivo %.0f mm · Similitud de amplitud %.3f'],s.D+s.eyeDist,s.logoW*1e3,s.score1));
end
estilo(fig,ink);
drawnow;
exportar(fig,[archivo '.png'],'png');
if any(num==[4 5]), exportar(fig,[archivo '.pdf'],'pdf'); end
if ismember(num,7:10), savefig(fig,[archivo '.fig']); end
end

function ax=panel(fig,pos)
ax=axes('Parent',fig,'Units','normalized','Position',pos,'Color','w', ...
    'FontName','Arial','FontSize',13,'LineWidth',1,'DefaultLineLineWidth',2);
if isprop(ax,'PositionConstraint'), ax.PositionConstraint='innerposition'; end
end

function imagen(ax,x,z,s,nombre,gamma)
if nargin<6, gamma=1; end
imagesc(ax,x*1e3,x*1e3,max(z,0).^gamma,[0 1]); colormap(ax,gray(256));
axis(ax,'image'); axis(ax,'xy'); ax.Color='k';
xlim(ax,[-.58 .58]*s.logoW*1e3);
ylim(ax,[-.68 .68]*s.logoH*1e3);
title(ax,nombre); xlabel(ax,'x virtual (mm)'); ylabel(ax,'y virtual (mm)');
end

function fase(ax,x,z,nombre)
imagesc(ax,x*1e3,x*1e3,z,[-pi pi]);
axis(ax,'image'); axis(ax,'xy'); colormap(ax,parula(256));
xlabel(ax,'x local (mm)'); ylabel(ax,'y local (mm)'); title(ax,nombre);
bar=barra(ax,'Fase (rad)');
bar.Ticks=[-pi 0 pi]; bar.TickLabels={'−π','0','π'}; bar.TickLabelInterpreter='none';
end

function bar=barra(ax,label)
bar=colorbar(ax);
bar.Label.String=label;
end

function encabezado(fig,titulo,bajada)
annotation(fig,'textbox',[.04 .915 .92 .055],'String',titulo,'LineStyle','none', ...
    'FontWeight','bold','FontSize',18,'Color',[.12 .16 .22],'FontName','Arial', ...
    'Interpreter','none','VerticalAlignment','middle','HorizontalAlignment','center');
annotation(fig,'textbox',[.04 .865 .92 .044],'String',bajada,'LineStyle','none', ...
    'FontSize',13,'Color',[.12 .16 .22],'FontName','Arial', ...
    'Interpreter','none','VerticalAlignment','middle','HorizontalAlignment','center');
end

function lg=leyenda(ax,items,nombres,lugar)
lg=legend(ax,items,nombres,'Location',lugar,'AutoUpdate','off','Box','off', ...
    'Color','w','FontName','Arial','FontSize',13,'Interpreter','none');
end

function escena(ax,s,g,V,F,num,azul,naranja,verde,ink)
hold(ax,'on'); axis(ax,'equal'); grid(ax,'on');
vidrio=[.65 .76 .82]; malla=[.65 .72 .77];
if num==7
    a=patch(ax,'Faces',F,'Vertices',V,'FaceColor',vidrio,'EdgeColor','none','FaceLighting','none');
else
    a=patch(ax,'Faces',F,'Vertices',V,'FaceColor','none','EdgeColor',malla,'LineWidth',.4);
end
world=@(p) p*s.R+s.center;
b=rectangulo(ax,world,s.W,s.W,0,verde,true);
c=plot3(ax,g.S(1),g.S(2),g.S(3),'s','Color',naranja,'MarkerFaceColor',naranja,'MarkerSize',7);
d=plot3(ax,g.E(1),g.E(2),g.E(3),'o','Color',ink,'MarkerFaceColor',ink,'MarkerSize',7);
e=rectangulo(ax,world,s.logoW,s.logoH,-s.D,azul,false);
f=rayo(ax,g.S,g.H,naranja,'-');
h=rayo(ax,g.H,g.E,azul,'-');
v=rayo(ax,g.H,g.Q,azul,'--');
% Los puntos del logo provienen de la intensidad numerica en milimetros reales.
[X,Y]=meshgrid(linspace(-.55,.55,120)*s.logoW,linspace(-.60,.60,70)*s.logoH);
im=interp2(s.xe,s.xe,s.Ie,X,Y,'linear',0);
sel=im>.07; q=world([X(sel),Y(sel),-s.D*ones(nnz(sel),1)]);
if ~isempty(q)
    scatter3(ax,q(:,1),q(:,2),q(:,3),2,1-im(sel).^0.5*(1-azul),'filled');
end
if num~=9
    marcas=[g.E;g.H;g.S;g.Q]+.045*s.R(2,:);
    tags={'Ojo','HOE','Iluminación','Plano virtual'};
    for k=1:4
        text(ax,marcas(k,1),marcas(k,2),marcas(k,3),tags{k}, ...
            'FontSize',13,'HorizontalAlignment','center','BackgroundColor','w','Margin',1);
    end
end
axis(ax,'tight'); axis(ax,'vis3d');
xlabel(ax,'X CAD (m)'); ylabel(ax,'Y CAD (m)'); zlabel(ax,'Z CAD (m)');
switch num
    case 8
        view(ax,s.R(1,:)); camup(ax,[0 0 1]); camproj(ax,'orthographic');
    case 9
        camtarget(ax,g.H); campos(ax,g.E); camup(ax,s.R(2,:));
        camproj(ax,'perspective'); camva(ax,100);
        axis(ax,'off');
    case 7
        view(ax,[.85 -.65 -.30]); camup(ax,[0 0 1]); camproj(ax,'orthographic');
    otherwise
        view(ax,[.75 .90 .80]); camup(ax,[0 0 1]); camproj(ax,'orthographic');
end
pos=ax.Position;
lg=leyenda(ax,[a b c d e f h v],{'Parabrisas','HOE','Fuente','Ojo','Plano virtual', ...
    'Incidente','Difractado','Prolongación virtual'},'southoutside');
lg.NumColumns=4; ax.Position=pos;
lg.Units='normalized';
lg.Position(1)=(1-lg.Position(3))/2;
lg.Position(2)=.07;
end

function p=rectangulo(ax,world,w,h,z,color,rellenar)
q=world([-.5*w -.5*h z;.5*w -.5*h z;.5*w .5*h z;-.5*w .5*h z]);
relleno='none';
if rellenar, relleno=color; end
p=patch(ax,'XData',q(:,1),'YData',q(:,2),'ZData',q(:,3), ...
    'FaceColor',relleno,'EdgeColor',color,'LineWidth',2);
end

function p=rayo(ax,a,b,color,style)
q=[a;b];
p=plot3(ax,q(:,1),q(:,2),q(:,3),style,'Color',color,'LineWidth',2.4);
end

function estilo(fig,ink)
for ax=reshape(findall(fig,'Type','axes'),1,[])
    set(ax,'XColor',ink,'YColor',ink,'ZColor',ink,'GridColor',[.59 .64 .70], ...
        'GridAlpha',.35,'MinorGridColor',[.70 .74 .79],'MinorGridAlpha',.3, ...
        'FontName','Arial','FontSize',13);
    set(ax.Title,'FontSize',16,'FontWeight','bold');
    set([ax.XLabel ax.YLabel ax.ZLabel],'FontSize',13);
end
set(findall(fig,'Type','text'),'Color',ink,'FontName','Arial','Interpreter','none');
set(findall(fig,'Type','legend'),'TextColor',ink,'EdgeColor',ink,'Color','w');
for bar=reshape(findall(fig,'Type','colorbar'),1,[])
    set(bar,'Color',ink,'FontName','Arial','FontSize',13);
    set(bar.Label,'Color',ink,'FontName','Arial','FontSize',13);
end
end

function exportar(fig,path,tipo)
% PNG 3200 x 1800 a 300 dpi. Usar print para conservar el lienzo en versiones antiguas.
w=32/3; h=6;
if exist('exportgraphics','file')==2 && ~verLessThan('matlab','25.1')
    try
        if strcmp(tipo,'png')
            exportgraphics(fig,path,'BackgroundColor','white','Resolution',300, ...
                'Width',w,'Height',h,'Units','inches','Padding','figure');
        else
            exportgraphics(fig,path,'BackgroundColor','white','ContentType','vector', ...
                'Width',w,'Height',h,'Units','inches','Padding','figure');
        end
        return
    catch ex
        warning('HOE:Exportacion','exportgraphics falló para %s. Se intentará print. %s',path,ex.message);
        hoe_final_resultados('registrar',fileparts(path), ...
            sprintf('Advertencia de exportgraphics en %s. Se intentó print: %s',path,ex.message));
    end
end
set(fig,'PaperUnits','inches','PaperPosition',[0 0 w h],'PaperSize',[w h], ...
    'PaperPositionMode','manual','InvertHardcopy','off');
if strcmp(tipo,'png')
    print(fig,path,'-dpng','-r300');
else
    print(fig,path,'-dpdf','-painters');
end
end
