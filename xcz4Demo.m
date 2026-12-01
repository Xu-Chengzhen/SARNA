function [rank1,s,merge,E] = xcz4Demo(s)
%XCZ4DEMO 主函数：基于深度学习配对矩阵 + 模拟退火的RNA二级结构预测
%Main function: RNA secondary structure prediction based on deep learning pairing matrix and simulated annealing
% 输入：s - RNA序列字符（A/C/G/U大写）
%Input: s - RNA sequence characters (A/C/G/U uppercase)
% 输出：rank1 - 排序后的茎区集合；s - RNA序列；merge - 最终dot-bracket结构；E - 最优自由能
%Output: rank1- The sorted set of stem regions; S-RNA sequence; Merge - final dot basket structure; E - Optimal Free Energy
% 算法流程：CNN配对概率矩阵 -> 阈值二值化 -> 提取茎区stem -> 相容性合并得到初始结构 -> 模拟退火优化自由能
%Algorithm process: CNN pairing probability matrix ->threshold binarization ->stem extraction ->compatibility merging to obtain initial structure ->simulated annealing to optimize free energy
% 兼容MATLAB R2016a

% === 序列
% s ='UCGGCGGUGGGGGAGCAUCUCCUGUAGGGGAGAUGUAACCCCCUUUACCUGCCGAACCCCGCCAGGCCCGGAAGGGAGCAACGGUAGGCAGGACGUC';
%s = 'GGCGGUUGCAGGUCUGCACCGCC';
 s = 'GGCCCCAUCGUCUAGCGGUUAGGACGCGGCCCUCUCAAGGCCGAAACGGGGGUUCGAUUCCCCCUGGGGUCACCA';
%s='gGCUGGACUCGUACUUCGGUACUGGAGAAACAGCC';
%s='CCAGGUUGAUUCUGCCUGAUAUGUGUGCUAGCGUCAAAGAUUUAGCCAUGCAUGCUUUUCGAACCCUCGUGGGGAGAGGCGGAUAGCUCAGUAAUACAGUUACAACAUAAGCUGCGUGUGUGGAUAACCUUGUUAAGAUAAGGCUAAGACUUAGCGUGUCGCACUUUUGUGAAGAAAGGCGACUUGAGCAGCAUUGGUUUCUGACCUAUCAGUUAGUAUGUUCUGUAAGGGAGAACAUAGACUAUGACGGGUAACGGGGGAUGCACGUCUGAUACCGGAGAGGAAGCCUUAGAGACAGCUUUCACGUCCAAGGAUGGCAGCAGGCGCGAAACUUACCCAAUUGUUUUUUGUGACAGAGGUAGUUAUGACGUAUUCUUUAGAGAGAGACCUUGUUAGACAUGGUCCAUAGCGACUGGAGGGCAAGUCUGGUGCCAGCAGCCGCGGUAAUUCCAGCUCCAGUAGUGCAUAUAC';
%s='GGCCGGCAUGGUCCCAGCCUCCUCGCUGGCGCCGGCUGGGCAACACCAUUGCACUCCGGUGGCGAAUGGGAC';
% s='GGCGUCCUUGUGGCGUC';

%使用数据集测试使用Test using the dataset
% T = readtable('RNAStructure_Test.csv');
% seq_list = T{:,1};  % 全部RNA序列，cell数组
% seq_L=length(seq_list);
% for seq_i=1:seq_L
%     s=seq_list{seq_i}         % 取出第i条序列
    M=[];
    P_pair=[];
    n_seq = length(s);

[P_pair, M] = test1(s);
% 向量化替换内层循环，提速
M(M >= 0.9) = 1;
M(M < 0.9) = 0;
 M2 = xcz4A(s);
 [m, n] = size(M);
 for i=1:m
     for j=1:n
         if M(i,j)<M2(i,j)
             M(i,j)=M2(i,j);
         end
     end
 end
  
[m, n] = size(M);

% 对角距离>2的位置，调用碱基配对判定
for i = 1:m
    for j = i+3:n
        if M(i,j) == 1
            M(i, j) = xcz4B(s(i), s(j));
        end
    end
end

ir = 3;
ic = 5;
rr = ir;
rc = ic;
total = 0;
stems = char(zeros(0, n)); %预分配，后续动态追加
while ir < m && ic < n
    rr = ir;
    rc = ic;
    while rr > 0 && rc < n
        [stem, count] = xcz4C(rr, rc, M);
        if count > 2
            total = total + 1;
            stems(total,:) = stem;
        end
        rr = rr - count - 1;
        rc = rc + count + 1;
    end
    rr = ir;
    rc = ic + 1;
    while rr > 0 && rc < n
        [stem, count] = xcz4C(rr, rc, M);
        if count > 2
            total = total + 1;
            stems(total,:) = stem;
        end
        rr = rr - count - 1;
        rc = rc + count + 1;
    end
    ir = ir + 1;
    ic = ic + 1;
end
[stema,stemb] = size(stems);
% if stema==0 %使用数据集测试使用，与最上方的for配合使用
%Test using the dataset, in conjunction with the 'for' at the top
%     fid=fopen('test.csv','a');
%     title=[s,s,0];
%     fprintf(fid,'%s,%s,%s\n',title(1:n_seq),title(n_seq+1:n_seq*2),title(n_seq*2+1:end));
%     fclose(fid);
%     continue;
% end
[stem, index] = xcz4D(stems);

%%%%这里通过约束函数对发夹环的限制  在茎区池中将小于三个未配对的碱基 向外拓展一位  防止产生错误解

k = 0;
l = 0;
num = 0;
logos = 0;
for i = 1:stema
   for j = 1:stemb
      if stems(i,j) == '(' && logos == 0
          for k = j:stemb
             if stems(i,k) == '.' && stems(i,k-1) == '('
                for l = k:stemb
                   if stems(i,l) == '.'
                       num = num + 1;
                   else
                       if num == 2
                          stems(i,k-1) = '.';
                          stems(i,k+2) = '.';
                          num = 0;
                          logos = 1;
                       end
                       break
                   end
                end
             end
          end
      end
      if j == stemb 
         logos = 0; 
         num = 0;
      end
   end
end
rank = xcz4I(stems);
R=rank;
[m_rank, ~] = size(rank);
j=1;
[merge,rank1] = xcz4H(stem, rank,[]);

% ===== 模拟退火，缓存重复size，减少计算开销 =====

T=100*n_seq;
L=40;
K=0.6;
l=1;
[E] = StructureTrans(s, merge);
E_1(1)=E;
disp(merge)
fprintf('Round 1 Free Energy：%6.2f\n',E)
if m_rank>5
Z=[];
merge_max={};
E_min=[];
% merge11=char([]);%Test using the dataset
while T>0.001
    merge11(1,:)=merge;
    F={};%保存merge中的茎区池
    
    for i=1:L
        [E1] = StructureTrans(s, merge);  %%计算自由能
        %%产生随机扰动   %%随机删除部分茎区，并重新选择茎区合并
        [a,~]=size(rank1);
        rank2=rank1;
        %rank3=rank1;
        merge2=merge;
        E3=E1;
        X=rand(1,a);
        Y=[];
        b=1;
        if a>=2
            for j=1:a
                if X(j)>=0.5%每个茎区按照0.5的概率进行删除
                    Y(b)=j;
                    b=b+1; 
                end
            end
            b=b-1;
            rank2(Y,:)=[];
%            b=b+1;
            if a-b>=2
            [merge1,rank3] = xcz4H(rank2(1,:), rank2,[]);%%合并可兼容的茎区
            [merge1,rank3,rank] = xcz4H(merge1, rank, rank1);%%合并可兼容的茎区
            end
            if (a-b)==1
                [merge1,rank3,rank] = xcz4H(rank2(1,:), rank, rank1);%%合并可兼容的茎区
            end
            if (a-b)==0
                [merge1,rank3,rank] = xcz4H(rank(1,:), rank, rank1);%%合并可兼容的茎区
            end
        end
        if a==1
            rank2(end,:)=[];
            if rand(1)>=0.5
                [merge1,rank3,rank] = xcz4H(rank(2,:), rank,rank1);%%合并可兼容的茎区
            else
                [merge1,rank3,rank] = xcz4H(rank(3,:), rank,rank1);%%合并可兼容的茎区
            end
        end
        [a,~]=size(rank2);
        rank2=[rank2;rank3];
        rank2(a+1,:)=[];
        [E2] = StructureTrans(s, merge1); %%计算自由能
        delta_e=E2-E1;%%新老能量的差值，
        if delta_e<=0 
            merge=merge1;  %%新好于旧，用新替代旧
            rank1=rank2;
            E1=E2;
            merge11(i,:)=merge;
        end
            if delta_e>=15
               merge11(i,:)=merge;
            end
            if delta_e<15&&delta_e>=0
                if exp(-delta_e/(10*T))>rand()  %%%以一定概率选择是否接受
                merge=merge1;
                rank1=rank2;
                E1=E2;
                merge11(i,:)=merge;
                end
            end
            if isempty(rank1)==1
               merge11(i,:)=merge;
            end      
        
        %%产生随机扰动2  %%随机选择某点变异。
        rank2=rank1;
        if rand>0.95  %按0.05的概率进行变动 
            [m,~]=size(rank2);
            if m>0
            n=randi(m);
              [c,d] = size(rank2(n,:));
               for j = 1:d
                  if rank2(n,j) == '('
                     rank2(n,j) = '.';
                     break;
                  end
               end
               for k = d:-1:1
                   if rank2(n,k) == ')'
                       rank2(n,k) = '.';
                       break;
                   end
               end
 
            merge1 = xcz4H(rank2(1,:), rank2,[]);%%变异后 再判断一次  能否相容性添加
%             if merge1==merge
%                 break;
%             end
            [E2] =StructureTrans(s, merge1); %%计算
        delta_e=E2-E1;%%差值，能量
        if delta_e<0 
            merge=merge1;  %%新好于旧，用新替代旧
            rank1=rank2;
                E1=E2;
                merge11(i,:)=merge;
        end
        if delta_e>=15
               merge11(i,:)=merge;
        end
        if delta_e<15&&delta_e>=0
            if exp(-delta_e/(10*T))>rand()  %%%以一定概率选择是否接受
                merge=merge1;
                rank1=rank2;
                E1=E2;
                merge11(i,:)=merge;
            end
        end  
            end
        end
        F{end+1}=rank1;
        if n_seq<45
            rank=R;
        end
        if n_seq>=45
            if mod(i, 5)==0
                rank=R;
            end
        end
        Z(i,l)=E1;
    end
     [E_1(l),W]=min(Z(:,l));
     merge=merge11(W,:);
     rank1=F{W};
     merge_max{end+1}=merge;
     E_min(l)=Z(W,l);
     l=l+1;          %迭代次数加1

    %%%温度不断下降
    T=T*K;
%     disp(merge)
    fprintf('Round %4.0f  Free Energy：%6.2f\n',l,E_1(l-1))
end



[E,N]=min(E_min);
merge=merge_max{N};
end
disp(merge)
disp(E)

%使用数据集测试使用，与最上方的for配合Test using the dataset, in conjunction with the 'for' at the top
% fid=fopen('test.csv','a');
% title=[s,merge,E];
% fprintf(fid,'%s,%s,%s\n',title(1:n_seq),title(n_seq+1:n_seq*2),title(n_seq*2+1:end));
% fclose(fid);

% end %使用数据集测试使用，与最上方的for配合Test using the dataset, in conjunction with the 'for' at the top


% figure(1);
% plot(1:(l-1),E_1);
% xlabel('迭代大轮次');
% ylabel('结构自由能值');
% title('自由能进化曲线');
% figure(2);
% Z=Z(:);
% plot(1:(l-1)*L,Z);
% xlabel('迭代小轮次');
% ylabel('结构自由能值');
% title('自由能进化曲线');
end

function [P_pair, P_original] = test1(rnaSequence, outputFile, weightMatFile)
%TEST1 基于预训练FCN模型，输出RNA碱基配对得分矩阵
% 输入：rnaSequence RNA序列；outputFile 输出csv路径；weightMatFile 模型权重mat文件
% 输出：P_pair 配对分数矩阵；P_original 原模型输出（未配对分数）
% 模型：FCN_U2，残差+上下采样，sigmoid输出；P_pair=1-P_original
    projectDir = fileparts(mfilename('fullpath'));
    if nargin < 1 || isempty(rnaSequence)
        rnaSequence = input('Please enter an RNA sequence (ACGU): ', 's');
    end
    if nargin < 2
        outputFile = fullfile(projectDir, 'pair_probability.csv');
    end
    if nargin < 3 || isempty(weightMatFile)
        weightMatFile = fullfile(projectDir, 'trained_model_U_A12.mat');
    end
    rnaSequence = upper(strtrim(rnaSequence));
    if isempty(rnaSequence) || any(~ismember(rnaSequence, 'ACGU'))
        error('test1:InvalidRNA', 'RNA sequence must contain only A, C, G and U.');
    end
    if ~exist(weightMatFile, 'file')
        error('test1:MissingWeights', ['Weights not found: %s\n' ...
            'Use the bundled trained_model_U_A12.mat or run convert_pth_to_mat.py ' ...
            'to convert the original .pth checkpoint.'], weightMatFile);
    end
    persistent cachedWeights cachedPath
    filePath = weightMatFile;
    if isempty(cachedWeights) || ~strcmp(cachedPath, filePath)
        d = load(filePath, 'weights');
        if ~isfield(d, 'weights')
            error('test1:WeightsFormat', 'Expected a weights struct in the .mat file.');
        end
        cachedWeights = d.weights;
        cachedPath = filePath;
    end
    W = cachedWeights;
    n = numel(rnaSequence);
    X = encodeRNA(rnaSequence, W.dimer);

    x1 = relu(groupnorm1(conv2d_same(X, W.Conv1), W.Conv1));
    odd1 = mod(size(x1,2), 2);
    x1 = maxpool2x2(x1);

    x2 = relu(groupnorm1(conv2d_same(x1, W.Conv2), W.Conv2));
    odd2 = mod(size(x2,2), 2);
    x2 = maxpool2x2(x2);

    x4 = relu(groupnorm1(conv2d_same(x2, W.Conv4), W.Conv4));
    u1 = x4 + x2;

    u2 = upsample2x_align_corners(u1);
    u2 = relu(groupnorm1(conv2d_same(u2, W.Up2), W.Up2));
    if odd2 ~= 0
        u2 = pad_bottom_right_one(u2);
    end

    u3 = upsample2x_align_corners(u2);
    u3 = groupnorm1(conv2d_same(u3, W.Up1), W.Up1);
    if odd1 ~= 0
        u3 = pad_bottom_right_one(u3);
    end

    x5 = relu(groupnorm1(conv2d_same(u3, W.Conv_1x1), W.Conv_1x1));
    P_full = 1 ./ (1 + exp(-x5));
    P_original = single(P_full(1:n, 1:n, 1));
    P_pair = single(1) - P_original;
    P_pair = max(0, min(1, P_pair));
end

function X = encodeRNA(rna, dimer)
%ENCODERNA RNA序列编码为二聚体特征矩阵，和data_set.stem1/f_dimer对齐
% 输入：rna序列；dimer预训练二聚体表
% 输出：X [m,m,10] 特征张量，m=max(32,序列长度)
    n = numel(rna);
    m = max(32, n);
    bases = 'ACGU';
    ids = zeros(1,n,'uint8');
    for k = 1:4
        ids(rna == bases(k)) = k;
    end
    code=zeros(n,n);
    for i=1:n
        code(i,:) = 4 * (double(ids(:))-1).' + double(ids(i).');
    end
    X = zeros(m,m,10,'single');
    table = single(dimer);
    for k=1:10
        A=[1:16];
        [tf, idx] = ismember(code, A);
        B = zeros(size(code));
        B(tf) = table(k,idx(tf));
        X(1:n,1:n,k) = B;
    end
end

function Y = conv2d_same(X, layer)
% 输入：X特征图；layer包含W卷积核、b偏置
% 输出：卷积结果Y
% 采用分块im2col矩阵乘法，降低内存占用，提速
    kernels = single(layer.W);
    [kh,kw,Cin,Cout] = size(kernels);
    [H,W,Cactual] = size(X);
    if Cactual ~= Cin
        error('conv2d_same:ChannelMismatch', 'Input channels %d differ from filter %d.',Cactual,Cin);
    end
    if mod(kh,2) == 0 || mod(kw,2) == 0
        error('conv2d_same:Kernel', 'Only odd-sized kernels with same padding are supported.');
    end
    ph = floor(kh/2);
    pw = floor(kw/2);
    Xp = zeros(H+2*ph, W+2*pw, Cin, 'single');
    Xp(1+ph:H+ph, 1+pw:W+pw, :) = single(X);
    hp = size(Xp,1);
    wp = size(Xp,2);
    Xp = Xp(:);
    filterMat = reshape(kernels,kh*kw*Cin,Cout);
    out = zeros(H*W,Cout,'single');
    tileSize = 4096;
    b = single(layer.b(:).');
    for first = 1:tileSize:H*W
        last = min(H*W, first+tileSize-1);
        positions = (first:last).';
        [r,c] = ind2sub([H,W], positions);
        patches = zeros(numel(positions),kh*kw*Cin,'single');
        t = 0;
        for ch=1:Cin
            for xk=1:kw
                for yk=1:kh
                    t = t + 1;
                    linearIdx = (r + yk - 1) + (c + xk - 2)*hp + (ch - 1)*hp*wp;
                    patches(:,t) = Xp(linearIdx);
                end
            end
        end
        out(first:last,:) = bsxfun(@plus, patches*filterMat, b);
    end
    Y = reshape(out,H,W,Cout);
end

function Y = groupnorm1(X, layer)
% 输入：X特征图；layer.gamma、beta缩放偏移
% 输出：归一化后Y
    x = single(X);
    mu = mean(x(:));
    v = mean((x(:) - mu).^2);
    Y = (x-mu) ./ sqrt(v + single(1e-5));
    gamma = reshape(single(layer.gamma),1,1,[]);
    beta = reshape(single(layer.beta),1,1,[]);
    Y = bsxfun(@plus,bsxfun(@times,Y,gamma),beta);
end

function Y = relu(X)
%RELU 激活函数
    Y = max(X, single(0));
end

function Y = maxpool2x2(X)
%MAXPOOL2X2 2×2最大池化，stride=2，和PyTorch对齐
    h = 2*floor(size(X,1)/2);
    w = 2*floor(size(X,2)/2);
    Y = max(max(X(1:2:h,1:2:w,:), X(2:2:h,1:2:w,:)), ...
        max(X(1:2:h,2:2:w,:), X(2:2:h,2:2:w,:)));
end

function Y = upsample2x_align_corners(X)
%UPSAMPLE2X_ALIGN_CORNERS 双线性上采样scale=2，align_corners=true
    [H,W,C] = size(X);
    [xx,yy] = meshgrid(linspace(1,W,2*W), linspace(1,H,2*H));
    Y = zeros(2*H,2*W,C,'single');
    for ch=1:C
        Y(:,:,ch) = single(interp2(double(X(:,:,ch)), xx, yy, 'linear'));
    end
end

function Y = pad_bottom_right_one(X)
%PAD_BOTTOM_RIGHT_ONE 右下填充一行一列0，对应PyTorch ConstantPad
    [H,W,C] = size(X);
    Y = zeros(H+1,W+1,C,'single');
    Y(1:H,1:W,:) = X;
end

function [merge,rank1,rank5] = xcz4H(stem, rank, rank2)
%XCZ4H 茎区相容性合并函数
% 输入：stem 根茎；rank 排序茎区集合；rank2 需要剔除的茎区
% 输出：merge 合并后的dot-bracket结构；rank1保留的茎区；rank5中间茎区
[m, n] = size(rank);
rank1(1,:)=stem;
[b,~]=size(rank2);
c=[];
a=1;
for i=1:b
    for j=1:m
        if isequal(rank2(i,:),rank(j,:))
            c(a)=j;
            a=a+1;
        end
    end
end
if ~isempty(c)
    rank(c,:)=[];
end
rank5=rank;
[m, n] = size(rank);
a=2;
for i = 1:m
    compatible = xcz4E(stem, rank(i, :));
    if compatible == 1
        for j = 1:n
            if rank(i, j) == '(' || rank(i, j) == ')'
                stem(1, j) = rank(i, j);
            end
        end
        rank1(a,:)=rank(i, :);
        a=a+1;
    end
end
merge = stem;
end

function compatible = xcz4E(stem1, stem2)
%XCZ4E 判断两个茎区是否相容（不冲突配对）
% 输入：stem1、stem2 两个dot-bracket茎串
% 输出：compatible 1相容，0冲突
l = length(stem1);
result = 0;
a = 0;
value1 = zeros(1, l);
value2 = zeros(1, l);
for i = 1:l
    if  stem1(i) == '('
        a = a+1;
    end
end
for i = 1:l
    if stem1(i) == '(' || stem1(i) == ')'
        value1(i) = 1;
    end
end
for i = 1:l
    value2(i) = 1;
end
for i = 1:l
    if stem2(i) == '('
        break;
    end
    value2(i) = 0;
end
for i = l:-1:1
    if stem2(i) == ')'
        break;
    end
    value2(i) = 0;
end
result = sum(bitand(value1, value2));
if result == 0 || result == a*2
    compatible = 1;
else
    compatible = 0;
end
for i=1:l
    if (stem1(i) == '(' || stem1(i) == ')') && (stem2(i) == '(' || stem2(i) == ')')
        compatible = 0;
    end
end
end

function [stem, index] = xcz4D(stems)
%XCZ4D 挑选最优根茎：配对数最多，跨度最大
% 输入：stems 全部提取茎区
% 输出：stem最优茎序列；index其下标
[m, n] = size(stems);
scores = zeros(m, 2);
for i = 1:m
    cnt = 0;
    sumL = 0;
    sumR = 0;
    for j = 1:n
        if stems(i, j) == '('
            cnt = cnt + 1;
            sumL = sumL + j;
        end
        if stems(i, j) == ')'
            sumR = sumR + j;
        end
    end
    scores(i,1) = cnt;
    scores(i,2) = sumR - sumL;
end
max_cnt = -1;
max_span = -1;
index = 1;
for i = 1:m
    if scores(i,1) > max_cnt
        max_cnt = scores(i,1);
        max_span = scores(i,2);
        index = i;
    elseif scores(i,1) == max_cnt
        if scores(i,2) > max_span
            max_span = scores(i,2);
            index = i;
        end
    end
end
stem = stems(index, :);
end

function [stem, count] = xcz4C(r, c, M)
%XCZ4C 从配对矩阵M提取连续茎区
% 输入：r,c起始坐标；M二值配对矩阵
% 输出：stem 茎的dot-bracket串；count连续配对碱基对数
[m, n] = size(M);
stem = repmat('.',1,m);
count = 0;
rr = r; cc = c;
while rr >=1 && cc <=n && M(rr, cc) == 1
    count = count + 1;
    rr = rr - 1;
    cc = cc + 1;
end
if count > 2
    for i=0:count-1
        pos_r = rr + 1 + i;
        pos_c = cc -1 - i;
        if pos_r >=1 && pos_c <=n
            stem(pos_r) = '(';
            stem(pos_c) = ')';
        end
    end
end
end

function match = xcz4B(a, b)
%XCZ4B RNA碱基配对判定：A-U, C-G, G-U等允许配对
% 输入：a,b 两个碱基字符
% 输出：match=1可配对，0不可配对
match = 0;
switch a
    case 'A'
        if b == 'U' || b == 'T'
            match = 1;
        end
    case 'C'
        if b == 'G'
            match = 1;
        end
    case 'G'
        if b == 'C' || b == 'U' || b == 'T'
            match = 1;
        end
    case 'U'
        if b == 'A' || b == 'G'
            match = 1;
        end
    case 'T'
        if b == 'A' || b == 'G'
            match = 1;
        end
    otherwise
        match = 0;
end
end

function [power, details] = StructureTrans(RNA, structure)
%STRUCTURETRAN RNA二级结构自由能计算
% 输入：RNA序列；structure dot-bracket字符串
% 输出：power总自由能；details各分项能量（茎、发夹、凸环、内环）
% 能量表和原Python版本完全一致，发夹/凸环/内环/堆叠碱基能量
    RNA = upper(RNA);
    n = numel(structure);
    if numel(RNA) ~= n
        error('StructureTrans:LengthMismatch', 'RNA and dot-bracket structure must have equal length.');
    end
    if ~all(ismember(RNA, 'ACGU'))
        error('StructureTrans:InvalidRNA', 'RNA may contain only A, C, G, U.');
    end
    if ~all(ismember(structure, '().'))
        error('StructureTrans:InvalidStructure', 'Structure may contain only ''('', '')'', and ''.''.');
    end
    depth = cumsum(double(structure == '(') - double(structure == ')'));
    if any(depth < 0) || (~isempty(depth) && depth(end) ~= 0)
        error('StructureTrans:Unbalanced', 'Dot-bracket parentheses are unbalanced.');
    end
    structure1 = structure;
    leftBracketPosition = [];
    leftBracketQueue = [];
    rightBracketQueue = [];
    Start = 0;
    End = 0;
    lock = 0;
    lock1 = 0;
    lock3 = 0;
    Inner = [];
    Convex = [];
    hair = [];
    topHair = '';
    bottomHair = '';
    stackEnergy = 0;
    hairpinEnergy = 0;
    bulgeEnergy = 0;
    internalEnergy = 0;
    stackCount = 0;
    hairpinTable = [0, 0, 5.7, 5.6, 5.6, 5.4, 5.9, 5.6, 6.4, 6.5, ...
        6.6, 6.7, 6.8, 6.9, 6.9, 7, 7.1, 7.1, 9, 10, ...
        11, 12, 13, 14, 15, 16, 17, 18, 19, 20, ...
        21, 22, 23, 24, 25, 26, 27, 28, 29, 30, ...
        31, 32, 33, 34, 35, 36, 37, 38, 39, 40, ...
        41, 42, 43, 44, 45];
    bulgeTable = [3.8, 2.8, 3.2, 3.6, 4, 4.4, 4.6, 4.7, 4.8, 4.9, ...
        5, 5.1, 5.2, 5.3, 5.4, 5.4, 5.5, 5.5, 8, 9, ...
        10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20];
    internalTable = [0, 0, 0, 1.7, 1.8, 2, 2.2, 2.3, 2.4, 2.5, ...
        2.6, 2.7, 2.8, 2.9, 3, 3, 3.1, 3.1, 5, 5, 5, 5, 5, 5];
    for i = 1:n
        if structure(i) == '('
            if lock1 == 1
                for j = (Start - 1):-1:1
                    if structure1(j) ~= '.', break; end
                    structure1(j) = 'D';
                end
                for j = (End + 1):n
                    if structure1(j) ~= '.', break; end
                    structure1(j) = 'D';
                end
                lock1 = 0;
                lock3 = 0;
                leftBracketQueue = [];
                rightBracketQueue = [];
            end
            lock = 1;
            leftBracketPosition(end + 1) = i;
        elseif structure(i) == ')' && lock == 1
            left = leftBracketPosition(end);
            if lock3 == 0
                loopLength = i - left - 1;
%                 if loopLength < 1 || loopLength > numel(hairpinTable)
%                     error('StructureTrans:HairpinLength', ...
%                         'Hairpin length %d is outside the original parameter table.', loopLength);
%                 end
                if  loopLength > numel(hairpinTable)
                    loopLength=55
                end
                hairpinEnergy = hairpinEnergy + hairpinTable(loopLength);
                hair(end + 1) = loopLength;
                lock3 = 1;
            end
            closeStem = (i == n || left == 1 || ...
                isAt(structure, left - 1, '.') || ...
                isAt(structure, i + 1, '.') || ...
                isAt(structure, i + 1, '(') || ...
                isAt(structure, left - 1, ')'));
            if closeStem
                structure1(left:i) = 'X';
                Start = left;
                End = i;
                if isAt(structure1, left - 1, '.') || isAt(structure1, i + 1, '.')
                    leftBracketQueue(end + 1) = Start;
                    rightBracketQueue(end + 1) = End;
                    topHair = bottomHair;
                    bottomHair = [RNA(left), RNA(i)];
                    if ~isempty(topHair) && ~isempty(bottomHair)
                        stackEnergy = stackEnergy + free_energy(bottomHair, topHair);
                        stackCount = stackCount + 1;
                    end
                    leftBracketPosition(end) = [];
                    lock1 = 1;
                    lock = 0;
                    topHair = '';
                    bottomHair = '';
                elseif isAt(structure1, Start - 1, 'D') || ...
                        isAt(structure1, Start - 1, ')') || ...
                        isAt(structure1, Start - 1, 'X') || ...
                        isAt(structure1, End + 1, '(')
                    for j = (End + 1):n
                        if structure1(j) ~= '.', break; end
                        structure1(j) = 'D';
                    end
                    topHair = bottomHair;
                    bottomHair = [RNA(left), RNA(i)];
                    if ~isempty(topHair) && ~isempty(bottomHair)
                        stackEnergy = stackEnergy + free_energy(bottomHair, topHair);
                        stackCount = stackCount + 1;
                    end
                    leftBracketPosition(end) = [];
                    lock1 = 1;
                    lock = 0;
                    topHair = '';
                    bottomHair = '';
                else
                    topHair = bottomHair;
                    bottomHair = [RNA(left), RNA(i)];
                    if ~isempty(topHair) && ~isempty(bottomHair)
                        stackEnergy = stackEnergy + free_energy(bottomHair, topHair);
                        stackCount = stackCount + 1;
                    end
                    leftBracketPosition(end) = [];
                    lock1 = 1;
                    lock = 0;
                    topHair = '';
                    bottomHair = '';
                end
            else
                topHair = bottomHair;
                bottomHair = [RNA(left), RNA(i)];
                if ~isempty(topHair) && ~isempty(bottomHair)
                    stackEnergy = stackEnergy + free_energy(bottomHair, topHair);
                    stackCount = stackCount + 1;
                end
                leftBracketPosition(end) = [];
            end
        elseif structure(i) == ')' && lock == 0
            left = leftBracketPosition(end);
            Start = left;
            End = i;
            boundaryFlag = isAt(structure1, Start - 1, 'D') || ...
                isAt(structure1, Start - 1, ')') || ...
                isAt(structure1, Start - 1, 'X');
            if boundaryFlag && ~isempty(leftBracketQueue) && ~isempty(rightBracketQueue)
                for j = (End + 1):n
                    if structure1(j) ~= '.', break; end
                    structure1(j) = 'D';
                end
                bottom = [RNA(leftBracketQueue(1)), RNA(rightBracketQueue(1))];
                top = [RNA(left), RNA(i)];
                stackEnergy = stackEnergy + free_energy(top, bottom);
                stackCount = stackCount + 1;
                leftBracketQueue = [];
                rightBracketQueue = [];
                leftBracketPosition(end) = [];
            else
                leftBracketQueue(end + 1) = left;
                rightBracketQueue(end + 1) = i;
                leftBracketPosition(end) = [];
            end
            if numel(leftBracketQueue) >= 2 && numel(rightBracketQueue) >= 2
                dl = abs(leftBracketQueue(1) - leftBracketQueue(2));
                dr = abs(rightBracketQueue(1) - rightBracketQueue(2));
                if dl == 1 && dr == 1
                    bottom = [RNA(leftBracketQueue(1)), RNA(rightBracketQueue(1))];
                    top = [RNA(leftBracketQueue(2)), RNA(rightBracketQueue(2))];
                    stackEnergy = stackEnergy + free_energy(top, bottom);
                    stackCount = stackCount + 1;
                    leftBracketQueue(1) = [];
                    rightBracketQueue(1) = [];
                elseif dl == 1 && dr > 1
                    Convex(end + 1) = dr - 1;
                    leftBracketQueue(1) = [];
                    rightBracketQueue(1) = [];
                elseif dl > 1 && dr == 1
                    Convex(end + 1) = dl - 1;
                    leftBracketQueue(1) = [];
                    rightBracketQueue(1) = [];
                elseif dl > 1 && dr > 1
                    Inner(end + 1) = (dl - 1) + (dr - 1);
                    leftBracketQueue(1) = [];
                    rightBracketQueue(1) = [];
                end
            end
            lock1 = 1;
            lock3 = 0;
        end
    end
    for j = 1:numel(Convex)
        idx = Convex(j);
%         if idx < 1 || idx > numel(bulgeTable)
%             error('StructureTrans:BulgeLength', 'Bulge length %d is outside the original parameter table.', idx);
%         end
        if idx > numel(bulgeTable)
            idx =31;
        end
        bulgeEnergy = bulgeEnergy + bulgeTable(idx);
    end
    for j = 1:numel(Inner)
        idx = Inner(j);
        if idx > numel(internalTable)
            continue;
        end
        if idx < 1
            error('StructureTrans:InternalLoopLength', 'Invalid internal loop length.');
        end
        internalEnergy = internalEnergy + internalTable(idx);
    end
    power = stackEnergy + hairpinEnergy + bulgeEnergy + internalEnergy;
    if nargout > 1
        details = struct( ...
            'stack', stackEnergy, ...
            'hairpin', hairpinEnergy, ...
            'bulge', bulgeEnergy, ...
            'internal', internalEnergy, ...
            'total', power, ...
            'stackCount', stackCount, ...
            'hairpinLengths', hair, ...
            'bulgeLengths', Convex, ...
            'internalLengths', Inner);
    end
end

function tf = isAt(s, pos, target)
%ISAT 安全下标读取，越界返回false
    tf = pos >= 1 && pos <= numel(s) && s(pos) == target;
end

function energy = free_energy(bottom, top)
%FREE_ENERGY 相邻碱基堆叠自由能查表，和原版python表完全一致
    bottom = upper(bottom);
    top = upper(top);
    pairNames = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'};
    values = [ ...
        -0.9, -1.1, -2.1, -2.2, -0.6, -1.4; ...
        -1.3, -0.9, -2.1, -2.4, -1.0, -1.3; ...
        -2.4, -2.2, -3.3, -3.4, -1.5, -2.5; ...
        -2.1, -2.1, -2.4, -3.3, -1.4, -2.1; ...
        -1.3, -1.4, -2.1, -2.5, -0.5,  1.3; ...
        -1.0, -0.6, -1.4, -1.5,  0.3, -0.5  ...
    ];
    row = find(strcmp(pairNames, bottom),1);
    col = find(strcmp(pairNames, top),1);
    if isempty(row) || isempty(col)
        energy = 0;
    else
        energy = values(row, col);
    end
end

function rank = xcz4I(stems)
%XCZ4I 茎区排序：优先配对数降序，配对数相同则跨度降序
% 输入：stems 全部茎区
% 输出：rank 排序后的茎区矩阵
[m, n] = size(stems);
scores = zeros(m, 2);
for i = 1:m
    cnt = 0;
    sumL = 0;
    sumR = 0;
    for j = 1:n
        if stems(i, j) == '('
            cnt = cnt + 1;
            sumL = sumL + j;
        end
        if stems(i, j) == ')'
            sumR = sumR + j;
        end
    end
    scores(i,1) = cnt;
    scores(i,2) = sumR - sumL;
end
stem_temp = [stems scores];
rank = sortrows(stem_temp, [-(n+1), -(n+2)]);
rank(:, n+2) = [];
rank(:, n+1) = [];
end