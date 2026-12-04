function varargout=hoe_final_resultados(accion,varargin)
% Historial, resumen y publicacion de una ejecucion completa.
switch accion
    case 'crear'
        varargout{1}=crear(varargin{:});
    case 'resumen'
        resumen(varargin{:});
    case 'registrar'
        registrar(varargin{:});
    case 'publicar'
        publicar(varargin{:});
end
end

function out=crear(root)
historial=fullfile(root,'historial');
[ok,msg]=mkdir(historial);
assert(ok,'%s',msg);
stamp=char(datetime('now','TimeZone','America/Mexico_City','Format','yyyyMMdd_HHmmss'));
out=fullfile(historial,stamp);
while ~crearExclusivo(out)
    assert(exist(out,'dir')==7,'No se pudo crear %s',out);
    % Reservar la carpeta de forma atomica y conservar el formato de fecha.
    pause(0.25);
    stamp=char(datetime('now','TimeZone','America/Mexico_City','Format','yyyyMMdd_HHmmss'));
    out=fullfile(historial,stamp);
end
end

function ok=crearExclusivo(path)
d=javaObject('java.io.File',path);
ok=d.mkdir();
end

function resumen(out,s)
f=fopen(fullfile(out,'resumen_resultados.txt'),'wt','n','UTF-8');
assert(f>=0,'No se pudo guardar el resumen en %s.',out);
cerrar=onCleanup(@() fclose(f));
fprintf(f,'HOE reflectivo | %s\n',s.origen);
if isfield(s,'tipoDatos'), fprintf(f,'Procedencia: %s\nCAD: %s | objetivo: %s\n',s.tipoDatos,s.cadEntrada,s.logoEntrada); end
fprintf(f,'Longitud de onda %.0f nm | incidencia %.1f grados | malla %d x %d\n', ...
    s.lambda*1e9,rad2deg(s.theta),s.N,s.N);
fprintf(f,'HOE %.1f x %.1f mm | pupila %.1f mm | logo %.1f mm\n', ...
    s.W*1e3,s.W*1e3,s.pupilRadius*2e3,s.logoW*1e3);
fprintf(f,'Distancias ojo-HOE %.3f m | HOE-virtual %.3f m | ojo-virtual %.3f m\n', ...
    s.eyeDist,s.D,s.eyeDist+s.D);
fprintf(f,'Semilla %d | iteraciones convencional %d, optimizada %d\n',s.seed,s.iterConv,s.iterOpt);
fprintf(f,'Captura relativa convencional / optimizada: %.4f / %.4f %%\n',100*s.capture0,100*s.capture);
fprintf(f,'Similitud de amplitud convencional / optimizada: %.5f / %.5f\n',s.score0,s.score1);
fprintf(f,'Maximo axial optimizado: %.3f m | error del adjunto: %.3g\n',s.bestDepth,s.adjErr);
fprintf(f,'Diferencias frente a R3 de 50 mm: %+.4f puntos porcentuales, %+.5f de similitud, %+.3f m\n', ...
    100*s.capture-37.68,s.score1-.901,s.bestDepth-2);
fprintf(f,'STL en mm | normalFlip %+d | ajuste %.1f mm, RMS %.3f um\n', ...
    s.normalFlip,s.radius*1e3,s.fitRMS*1e6);
fprintf(f,'Paso maximo de fase por curvatura %.3f rad | residuo compensado %.3g\n',s.phaseStep,s.compResidual);
if s.curvedValid
    fprintf(f,'Curvo sin compensar: captura %.4f %%, similitud %.5f\n',100*s.curvedCapture,s.curvedScore);
else
    fprintf(f,'Advertencia: fase curva submuestreada; se omite el resultado sin compensar.\n');
end
fprintf(f,'Advertencia: el STL no certifica el lado del habitaculo; confirmar el montaje.\n');
fprintf(f,'Modelo escalar en aire, compensacion idealizada, sin propagacion multicapa explicita.\n');
fprintf(f,'Datos numericos guardados. Estado de las figuras a continuacion.\n');
end

function registrar(out,mensaje)
f=fopen(fullfile(out,'resumen_resultados.txt'),'at','n','UTF-8');
assert(f>=0,'No se pudo actualizar el resumen en %s.',out);
cerrar=onCleanup(@() fclose(f));
fprintf(f,'%s\n',mensaje);
end

function publicar(out)
root=fileparts(fileparts(out));
ultimo=fullfile(root,'ultima_ejecucion');
lock=fullfile(root,'.publicando');
% Copiar primero a una carpeta temporal en el mismo disco.
stage=tempname(root);
limpiar=onCleanup(@() limpiarCarpeta(stage));
[ok,msg]=copyfile(out,stage);
assert(ok,'%s',msg);
% El sistema operativo libera el bloqueo aunque MATLAB se interrumpa.
f=javaObject('java.io.RandomAccessFile',lock,'rw');
liberar=onCleanup(@() f.close());
canal=f.getChannel();
t=tic;
bloqueo=canal.tryLock();
while isempty(bloqueo)
    assert(toc(t)<30,'Otra publicacion mantiene el bloqueo %s.',lock);
    pause(0.2);
    bloqueo=canal.tryLock();
end
% Una ejecucion mas tardia que ya se publico conserva precedencia.
[~,run]=fileparts(out);
marca=fullfile(ultimo,'ejecucion.txt');
if exist(marca,'file')==2
    orden=sort({run,strtrim(fileread(marca))});
    if ~strcmp(orden{end},run), return; end
end
fid=fopen(fullfile(stage,'ejecucion.txt'),'wt');
assert(fid>=0,'No se pudo escribir la marca de la ejecucion.');
fprintf(fid,'%s\n',run);
fclose(fid);
anterior=tempname(root);
hayAnterior=exist(ultimo,'dir')==7;
if hayAnterior
    [ok,msg]=movefile(ultimo,anterior);
    assert(ok,'%s',msg);
end
[ok,msg]=movefile(stage,ultimo);
if ~ok && hayAnterior
    [restaurado,detalle]=movefile(anterior,ultimo);
    assert(restaurado,'Resultados previos en %s. Error al restaurar: %s',anterior,detalle);
end
assert(ok,'%s',msg);
if hayAnterior, limpiarCarpeta(anterior); end
end

function limpiarCarpeta(path)
if exist(path,'dir')==7, rmdir(path,'s'); end
end
