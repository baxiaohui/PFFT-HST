function invert01_file(inpath, outpath)
% Taibin Liu 2025.9.3
%
% invert01_file  将文本文件中的 '0' 与 '1' 互换，并写到 outpath
% 其它字符（如换行、空格、逗号等）保持不变。
%
% 用法:
%   invert01_file('nav_bits_PRN03.txt', 'nav_bits_PRN03_inverted.txt')

    arguments
        inpath  (1,1) string
        outpath (1,1) string
    end

    % 以二进制方式读取，避免平台换行差异
    [fid_in, msg] = fopen(inpath, 'rb');
    assert(fid_in > 0, "无法打开输入文件: %s", msg);
    cleaner = onCleanup(@() fclose(fid_in));

    data = fread(fid_in, Inf, '*uint8');   % 按字节读入

    % 仅对 '0' 和 '1' 进行互换，其他字节不动
    is01 = (data == uint8('0')) | (data == uint8('1'));
    sub = data(is01);
    % 翻转：'0'->'1'，'1'->'0'
    sub = uint8('1') - (sub - uint8('0'));
    data(is01) = sub;

    % 写出新文件
    [fid_out, msg2] = fopen(outpath, 'wb');
    assert(fid_out > 0, "无法创建输出文件: %s", msg2);
    fwrite(fid_out, data, 'uint8');
    fclose(fid_out);
end
