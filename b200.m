clear; clc;

filename = 'lte_tx_dump.dat';
n_prb_used = 25;

switch n_prb_used
    case 6
        fs = 1.92e6;
    case 25
        fs = 7.68e6;
    case 50
        fs = 15.36e6;
    otherwise
        error('Укажите корректное значение n_prb_used: 6, 25 или 50.');
end

%% 2. Чтение I/Q-сэмплов (берем первые 50 мс, чтобы не перегружать память)
fid = fopen(filename, 'rb');
if fid == -1
    error('Файл %s не найден. Проверьте текущую папку MATLAB.', filename);
end


samplesToRead = round(fs * 0.05) * 2;
raw_data = fread(fid, samplesToRead, 'float32');
fclose(fid);

rxWaveform = complex(raw_data(1:2:end), raw_data(2:2:end));
rxWaveform = rxWaveform / max(abs(rxWaveform));

fprintf('Загружено %.1f мс сигнала (fs = %.2f МГц).\n', ...
    (length(rxWaveform)/fs)*1000, fs/1e6);

enb = struct();
enb.NDLRB = 6;
enb.CyclicPrefix = 'Normal';
enb.DuplexMode = 'FDD';

ofdmInfo = lteOFDMInfo(enb); % Целевая частота 1.92 МГц
if fs ~= ofdmInfo.SamplingRate
    rxWaveformResampled = resample(rxWaveform, ofdmInfo.SamplingRate, fs);
else
    rxWaveformResampled = rxWaveform;
end

fprintf('Поиск PSS/SSS и определение Cell ID...\n');
[NCellID, offset] = lteCellSearch(enb, rxWaveformResampled);
enb.NCellID = NCellID;
fprintf('Синхронизация успешна! Physical Cell ID (PCI): %d\n', NCellID);

rxWaveformSync = rxWaveformResampled(1 + offset : end);

fOffset = lteFrequencyOffset(enb, rxWaveformSync);
rxWaveformSync = lteFrequencyCorrect(enb, rxWaveformSync, fOffset);

samplesPerFrame = ofdmInfo.SamplingRate * 10e-3; % 19200 отсчетов
if length(rxWaveformSync) < samplesPerFrame
    error('Слишком короткая запись. Запишите сигнал длительностью хотя бы 1-2 секунды.');
end
rxFrame = rxWaveformSync(1:samplesPerFrame);

cec.PilotAverage = 'UserDefined';
cec.FreqWindow = 9;
cec.TimeWindow = 9;
cec.InterpType = 'Cubic';
cec.InterpWindow = 'Centered';
cec.InterpWinSize = 1;

enb.CellRefP = 1; % Базовое значение для первичной демодуляции сетки
rxGrid = lteOFDMDemodulate(enb, rxFrame);
[hest, nest] = lteDLChannelEstimate(enb, cec, rxGrid);

pbchIndices = ltePBCHIndices(enb);
[pbchRx, pbchHest] = lteExtractResources(pbchIndices, rxGrid, hest);

% ltePBCHDecode проверяет CRC для 1, 2 и 4 антенных портов автоматически
[bchBits, pbchSymbols, nfmod4, mib, CellRefP] = ltePBCHDecode(enb, pbchRx, pbchHest, nest);

if CellRefP == 0
    fprintf('\n[ОШИБКА] Не удалось декодировать MIB (ошибка проверки CRC).\n');
    fprintf('Проверьте, совпадает ли переменная n_prb_used с параметром n_prb в enb.conf!\n');
else
    % Парсинг битов MIB в структуру параметров сети
    enb = lteMIB(mib, enb);
    enb.CellRefP = CellRefP;
    
    % Вычисление полного номера кадра SFN (8 бит из MIB + 2 бита из фазы PBCH)
    enb.NFrame = enb.NFrame + nfmod4;
    
    % Перевод RB в МГц
    bwMap = containers.Map([6, 15, 25, 50, 75, 100], [1.4, 3, 5, 10, 15, 20]);
    bwMHz = bwMap(enb.NDLRB);
    
    fprintf('Результаты MIB\n');
    fprintf('1. Ширина нисходящего канала (DL BW): %d RB (%.1f МГц)\n', enb.NDLRB, bwMHz);
    fprintf('2. System Frame Number (SFN):         %d (из 1023)\n', enb.NFrame);
    fprintf('3. Конфигурация антенн на TX:         %d порт(а) (CellRefP = %d)\n', enb.CellRefP, enb.CellRefP);
    fprintf('PHICH: Duration = %s, Ng = %s\n', enb.PHICHDuration, enb.Ng);
end
