close all
clc
% gọi đến các hàm điều chế OFDM trong thư viện Communication toolbox 
ofdmMod = comm.OFDMModulator(); 
ofdmMod.FFTLength = 128;        
ofdmMod.PilotInputPort = true;      % chèn pilot
ofdmMod.PilotCarrierIndices = cat(3,[12; 40; 54; 76; 90; 118],[13; 39; 55; 75; 91; 117]);   % vị trí chèn pilot
ofdmMod.InsertDCNull=true; 
ofdmMod.NumTransmitAntennas = 2;    % anten phát = 2
ofdmDemod = comm.OFDMDemodulator(ofdmMod);  % gọi đến các hàm giải điều chế OFDM
ofdmDemod.NumReceiveAntennas = 2;   % anten thu = 2
ofdmModDim = info(ofdmMod); % lấy thông tin 
numData = ofdmModDim.DataInputSize(1); % số sóng mang con = 104
numSym = ofdmModDim.DataInputSize(2); % số kí hiệu OFDM
numTxAnt = ofdmModDim.DataInputSize(3); % số anten phát
Eb_N0_dB = 0:1:40; % dải SNR xét 

for j = 1:length(Eb_N0_dB)
nframes = 4000; % số khung 
M = 64; % 64-QAM
data = randi([0 M-1], nframes * numData, numSym, numTxAnt); % tạo data 
modData = qammod(data(:),M);    % điều chế 64-QAM
modData = reshape(modData, nframes*numData, numSym, numTxAnt);
errorRate = comm.ErrorRate; % gọi hàm tính tỷ lệ lỗi bit
for k = 1:nframes
% chỉ số cho hàng thứ k của khung OFDM
indData = (k-1)*ofdmModDim.DataInputSize(1)+1:k*numData;
% tạo kí hiệu pilot
pilotData = complex(rand(ofdmModDim.PilotInputSize), rand(ofdmModDim.PilotInputSize));
% điều chế OFDM
dataOFDM = ofdmMod(modData(indData,:,:),pilotData);
% ma trận kênh MIMO Rayleigh fading
chGain = complex(randn(2,2),randn(2,2))/sqrt(2);
% thêm nhiễu Gaussian 
receivedSignal = awgn(dataOFDM*chGain,Eb_N0_dB(j));
% cân bằng MMSE
    H_k = squeeze(chGain); 
    EbN0_lin = 10^(Eb_N0_dB(j)/10);
    noiseVar = 1 / (EbN0_lin * log2(M));
    W_k = (H_k' *H_k + noiseVar * eye(2)) \ H_k';
    size(W_k)
    rxSigMF = W_k.' * receivedSignal.';
% giải điều chế OFDM
receivedOFDMData = ofdmDemod(rxSigMF.');
% giải điều chế 64-QAM
receivedData = qamdemod(receivedOFDMData(:),M);
% tính BER
dataTmp = data(indData,:,:);
txBits = de2bi(dataTmp(:), log2(M), 'left-msb');
txBits = txBits(:);
rxBits = de2bi(receivedData, log2(M), 'left-msb');
rxBits = rxBits(:);
ber = errorRate(txBits, rxBits);
end
BER(j) = ber(1);
end
BER = BER;
% vẽ đồ thị 
semilogy(Eb_N0_dB,BER,'r','LineWidth',2);
axis([0 40 10^-3 1])
grid on
xlabel('Eb/No, dB');
ylabel('Bit Error Rate');
head = strcat('MMSE detector performances of MIMO - OFDM system combined with 64-QAM modulation' );
title(head);