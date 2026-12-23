// MD5 of a Uint8Array as a hex string (RFC 1321); browsers have no built-in MD5.
// PHG hapIDs are the MD5 of the haplotype sequence, so it tells whether a fetched sequence is the right one.
const S = [7, 12, 17, 22, 5, 9, 14, 20, 4, 11, 16, 23, 6, 10, 15, 21];
const K = Int32Array.from({ length: 64 }, (_, i) => Math.floor(Math.abs(Math.sin(i + 1)) * 4294967296) | 0);

export function md5(bytes) {
    const n = bytes.length;
    let a0 = 0x67452301, b0 = 0xefcdab89 | 0, c0 = 0x98badcfe | 0, d0 = 0x10325476;
    const w = new Int32Array(16);
    const block = (buf, o) => {
        for (let i = 0; i < 16; i++, o += 4) w[i] = buf[o] | buf[o + 1] << 8 | buf[o + 2] << 16 | buf[o + 3] << 24;
        let a = a0, b = b0, c = c0, d = d0;
        for (let i = 0; i < 64; i++) {
            let f, g;
            const r = i >> 4;
            if (r === 0) { f = (b & c) | (~b & d); g = i; }
            else if (r === 1) { f = (d & b) | (~d & c); g = (5 * i + 1) & 15; }
            else if (r === 2) { f = b ^ c ^ d; g = (3 * i + 5) & 15; }
            else { f = c ^ (b | ~d); g = (7 * i) & 15; }
            f = (f + a + K[i] + w[g]) | 0;
            const s = S[r * 4 + (i & 3)];
            a = d; d = c; c = b;
            b = (b + (f << s | f >>> (32 - s))) | 0;
        }
        a0 = (a0 + a) | 0; b0 = (b0 + b) | 0; c0 = (c0 + c) | 0; d0 = (d0 + d) | 0;
    };
    const full = n - (n % 64);
    for (let o = 0; o < full; o += 64) block(bytes, o);
    // last block(s): remaining bytes, 0x80, zeros, length in bits (64-bit little endian)
    const rest = n - full, tail = new Uint8Array(rest < 56 ? 64 : 128);
    tail.set(bytes.subarray(full));
    tail[rest] = 0x80;
    const view = new DataView(tail.buffer);
    view.setUint32(tail.length - 8, (n << 3) >>> 0, true);
    view.setUint32(tail.length - 4, Math.floor(n / 536870912), true);
    for (let o = 0; o < tail.length; o += 64) block(tail, o);
    return [a0, b0, c0, d0].map(x => [0, 8, 16, 24].map(s => (x >>> s & 255).toString(16).padStart(2, '0')).join('')).join('');
}
