//***************************************************************************/
// This software is released under the 2-Clause BSD license, included
// below.
//
// Copyright (c) 2019, Aous Naman
// Copyright (c) 2019, Kakadu Software Pty Ltd, Australia
// Copyright (c) 2019, The University of New South Wales, Australia
// Copyright (c) 2024, Intel Corporation
// Copyright (c) 2026, Osamu Watanabe
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
// 1. Redistributions of source code must retain the above copyright
// notice, this list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright
// notice, this list of conditions and the following disclaimer in the
// documentation and/or other materials provided with the distribution.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
// IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
// TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
// PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
// TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
// PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
// LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
// NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//***************************************************************************/
// This file is part of the OpenJPH software implementation.
// File: ojph_block_encoder_wasm.cpp
//***************************************************************************/


#include <cassert>
#include <cstring>
#include <cstdint>
#include <climits>
#include <wasm_simd128.h>
#include <mutex>

#include "ojph_mem.h"
#include "ojph_arch.h"
#include "ojph_block_encoder.h"
#include "ojph_message.h"

#ifdef OJPH_COMPILER_MSVC
  #define likely(x)       (x)
  #define unlikely(x)     (x)
#else
  #define likely(x)       __builtin_expect((x), 1)
  #define unlikely(x)     __builtin_expect((x), 0)
#endif

namespace ojph {
  namespace local {

    /////////////////////////////////////////////////////////////////////////
    // tables
    /////////////////////////////////////////////////////////////////////////

    //VLC encoding
    // index is (c_q << 8) + (rho << 4) + eps
    // data is  (cwd << 8) + (cwd_len << 4) + eps
    // table 0 is for the initial line of quads
    static ui32 vlc_tbl0[2048];
    static ui32 vlc_tbl1[2048];

    //UVLC encoding
    static ui32 uvlc_tbl_pair1[33 * 33];
    static ui32 uvlc_tbl_pair2[33 * 33];
    static ui32 ulvc_cwd_pre[33];
    static int ulvc_cwd_pre_len[33];
    static ui32 ulvc_cwd_suf[33];
    static int ulvc_cwd_suf_len[33];

    /////////////////////////////////////////////////////////////////////////
    static bool vlc_init_tables()
    {
      struct vlc_src_table { int c_q, rho, u_off, e_k, e_1, cwd, cwd_len; };
      vlc_src_table tbl0[] = {
    #include "table0.h"
      };
      size_t tbl0_size = sizeof(tbl0) / sizeof(vlc_src_table);

      si32 pattern_popcnt[16];
      for (ui32 i = 0; i < 16; ++i)
        pattern_popcnt[i] = (si32)population_count(i);

      vlc_src_table* src_tbl = tbl0;
      ui32 *tgt_tbl = vlc_tbl0;
      size_t tbl_size = tbl0_size;
      for (int i = 0; i < 2048; ++i)
      {
        int c_q = i >> 8, rho = (i >> 4) & 0xF, emb = i & 0xF;
        if (((emb & rho) != emb) || (rho == 0 && c_q == 0))
          tgt_tbl[i] = 0;
        else
        {
          vlc_src_table *best_entry = NULL;
          if (emb) // u_off = 1
          {
            int best_e_k = -1;
            for (size_t j = 0; j < tbl_size; ++j)
            {
              if (src_tbl[j].c_q == c_q && src_tbl[j].rho == rho)
                if (src_tbl[j].u_off == 1)
                  if ((emb & src_tbl[j].e_k) == src_tbl[j].e_1)
                  {
                    //now we need to find the smallest cwd with the highest
                    // number of bits set in e_k
                    int ones_count = pattern_popcnt[src_tbl[j].e_k];
                    if (ones_count >= best_e_k)
                    {
                      best_entry = src_tbl + j;
                      best_e_k = ones_count;
                    }
                  }
            }
          }
          else // u_off = 0
          {
            for (size_t j = 0; j < tbl_size; ++j)
            {
              if (src_tbl[j].c_q == c_q && src_tbl[j].rho == rho)
                if (src_tbl[j].u_off == 0)
                {
                  best_entry = src_tbl + j;
                  break;
                }
            }
          }
          assert(best_entry);
          tgt_tbl[i] = (ui16)((best_entry->cwd<<8) + (best_entry->cwd_len<<4)
                             + best_entry->e_k);
        }
      }

      vlc_src_table tbl1[] = {
    #include "table1.h"
      };
      size_t tbl1_size = sizeof(tbl1) / sizeof(vlc_src_table);

      src_tbl = tbl1;
      tgt_tbl = vlc_tbl1;
      tbl_size = tbl1_size;
      for (int i = 0; i < 2048; ++i)
      {
        int c_q = i >> 8, rho = (i >> 4) & 0xF, emb = i & 0xF;
        if (((emb & rho) != emb) || (rho == 0 && c_q == 0))
          tgt_tbl[i] = 0;
        else
        {
          vlc_src_table *best_entry = NULL;
          if (emb) // u_off = 1
          {
            int best_e_k = -1;
            for (size_t j = 0; j < tbl_size; ++j)
            {
              if (src_tbl[j].c_q == c_q && src_tbl[j].rho == rho)
                if (src_tbl[j].u_off == 1)
                  if ((emb & src_tbl[j].e_k) == src_tbl[j].e_1)
                  {
                    //now we need to find the smallest cwd with the highest
                    // number of bits set in e_k
                    int ones_count = pattern_popcnt[src_tbl[j].e_k];
                    if (ones_count >= best_e_k)
                    {
                      best_entry = src_tbl + j;
                      best_e_k = ones_count;
                    }
                  }
            }
          }
          else // u_off = 0
          {
            for (size_t j = 0; j < tbl_size; ++j)
            {
              if (src_tbl[j].c_q == c_q && src_tbl[j].rho == rho)
                if (src_tbl[j].u_off == 0)
                {
                  best_entry = src_tbl + j;
                  break;
                }
            }
          }
          assert(best_entry);
          tgt_tbl[i] = (ui16)((best_entry->cwd<<8) + (best_entry->cwd_len<<4)
                             + best_entry->e_k);
        }
      }


      return true;
    }

    /////////////////////////////////////////////////////////////////////////
    static bool uvlc_init_tables()
    {
      //code goes from 0 to 31, extension and 32 are not supported here
      ulvc_cwd_pre[0] = 0; ulvc_cwd_pre[1] = 1; ulvc_cwd_pre[2] = 2;
      ulvc_cwd_pre[3] = 4; ulvc_cwd_pre[4] = 4;
      ulvc_cwd_pre_len[0] = 0; ulvc_cwd_pre_len[1] = 1;
      ulvc_cwd_pre_len[2] = 2;
      ulvc_cwd_pre_len[3] = 3; ulvc_cwd_pre_len[4] = 3;
      ulvc_cwd_suf[0] = 0; ulvc_cwd_suf[1] = 0; ulvc_cwd_suf[2] = 0;
      ulvc_cwd_suf[3] = 0; ulvc_cwd_suf[4] = 1;
      ulvc_cwd_suf_len[0] = 0; ulvc_cwd_suf_len[1] = 0;
      ulvc_cwd_suf_len[2] = 0;
      ulvc_cwd_suf_len[3] = 1; ulvc_cwd_suf_len[4] = 1;
      for (int i = 5; i < 33; ++i)
      {
        ulvc_cwd_pre[i] = 0;
        ulvc_cwd_pre_len[i] = 3;
        ulvc_cwd_suf[i] = (ui32)(i-5);
        ulvc_cwd_suf_len[i] = 5;
      }
      return true;
    }

    /////////////////////////////////////////////////////////////////////////
    static void uvlc_init_pair_tables()
    {
      for (int uq0 = 0; uq0 < 33; ++uq0) {
        for (int uq1 = 0; uq1 < 33; ++uq1) {
          ui32 cwd; int len;

          cwd = 0; len = 0;
          if (uq0 > 2 && uq1 > 2) {
            cwd |= ulvc_cwd_pre[uq0 - 2];
            len += ulvc_cwd_pre_len[uq0 - 2];
            cwd |= ulvc_cwd_pre[uq1 - 2] << len;
            len += ulvc_cwd_pre_len[uq1 - 2];
            cwd |= ulvc_cwd_suf[uq0 - 2] << len;
            len += ulvc_cwd_suf_len[uq0 - 2];
            cwd |= ulvc_cwd_suf[uq1 - 2] << len;
            len += ulvc_cwd_suf_len[uq1 - 2];
          } else if (uq0 > 2 && uq1 > 0) {
            cwd |= ulvc_cwd_pre[uq0];
            len += ulvc_cwd_pre_len[uq0];
            cwd |= (ui32)(uq1 - 1) << len;
            len += 1;
            cwd |= ulvc_cwd_suf[uq0] << len;
            len += ulvc_cwd_suf_len[uq0];
          } else {
            cwd |= ulvc_cwd_pre[uq0];
            len += ulvc_cwd_pre_len[uq0];
            cwd |= ulvc_cwd_pre[uq1] << len;
            len += ulvc_cwd_pre_len[uq1];
            cwd |= ulvc_cwd_suf[uq0] << len;
            len += ulvc_cwd_suf_len[uq0];
            cwd |= ulvc_cwd_suf[uq1] << len;
            len += ulvc_cwd_suf_len[uq1];
          }
          uvlc_tbl_pair1[uq0 * 33 + uq1] = (cwd << 5) | (ui32)len;

          cwd = 0; len = 0;
          cwd |= ulvc_cwd_pre[uq0];
          len += ulvc_cwd_pre_len[uq0];
          cwd |= ulvc_cwd_pre[uq1] << len;
          len += ulvc_cwd_pre_len[uq1];
          cwd |= ulvc_cwd_suf[uq0] << len;
          len += ulvc_cwd_suf_len[uq0];
          cwd |= ulvc_cwd_suf[uq1] << len;
          len += ulvc_cwd_suf_len[uq1];
          uvlc_tbl_pair2[uq0 * 33 + uq1] = (cwd << 5) | (ui32)len;
        }
      }
    }

    /////////////////////////////////////////////////////////////////////////
    bool initialize_block_encoder_tables_wasm() {
      static bool tables_initialized = false;
      static std::once_flag tables_initialized_flag;
      std::call_once(tables_initialized_flag, []() {
        memset(vlc_tbl0, 0, 2048 * sizeof(ui32));
        memset(vlc_tbl1, 0, 2048 * sizeof(ui32));
        tables_initialized = vlc_init_tables();
        tables_initialized = tables_initialized && uvlc_init_tables();
        uvlc_init_pair_tables();
      });
      return tables_initialized;
    }

    /////////////////////////////////////////////////////////////////////////
    //
    /////////////////////////////////////////////////////////////////////////
    struct mel_struct {
      //storage
      ui8* buf;      //pointer to data buffer
      ui32 pos;      //position of next writing within buf
      ui32 buf_size; //size of buffer, which we must not exceed

      // all these can be replaced by bytes
      int remaining_bits; //number of empty bits in tmp
      int tmp;            //temporary storage of coded bits
      int run;            //number of 0 run
      int k;              //state
      int threshold;      //threshold where one bit must be coded
    };

    //////////////////////////////////////////////////////////////////////////
    static inline void
    mel_init(mel_struct* melp, ui32 buffer_size, ui8* data)
    {
      melp->buf = data;
      melp->pos = 0;
      melp->buf_size = buffer_size;
      melp->remaining_bits = 8;
      melp->tmp = 0;
      melp->run = 0;
      melp->k = 0;
      melp->threshold = 1; // this is 1 << mel_exp[melp->k];
    }

    static const int mel_exp[13] = {0,0,0,1,1,1,2,2,2,3,3,4,5};

    //////////////////////////////////////////////////////////////////////////
    static inline void
    mel_emit_bits(mel_struct* melp, ui32 bits, int num_bits)
    {
      melp->tmp = (melp->tmp << num_bits) | (int)bits;
      melp->remaining_bits -= num_bits;
      if (melp->remaining_bits <= 0) {
        int excess = -melp->remaining_bits;
        ui8 byte = (ui8)(melp->tmp >> excess);
        melp->buf[melp->pos++] = byte;
        melp->tmp &= (1 << excess) - 1;
        melp->remaining_bits += 8 - (byte == 0xFF);
      }
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    mel_encode(mel_struct* melp, bool bit)
    {
      if (bit == false) {
        ++melp->run;
        if (melp->run >= melp->threshold) {
          mel_emit_bits(melp, 1, 1);
          melp->run = 0;
          melp->k = ojph_min(12, melp->k + 1);
          melp->threshold = 1 << mel_exp[melp->k];
        }
      } else {
        int t = mel_exp[melp->k];
        mel_emit_bits(melp, (ui32)melp->run & ((1u << t) - 1), t + 1);
        melp->run = 0;
        melp->k = ojph_max(0, melp->k - 1);
        melp->threshold = 1 << mel_exp[melp->k];
      }
    }

    //////////////////////////////////////////////////////////////////////////
    // static inline void
    // mel_advance_run(mel_struct* melp, ui32 n)
    // {
    //   ui32 remaining = n;
    //   while (remaining > 0) {
    //     ui32 space = (ui32)melp->threshold - (ui32)melp->run;
    //     if (remaining >= space) {
    //       remaining -= space;
    //       mel_emit_bits(melp, 1, 1);
    //       melp->run = 0;
    //       melp->k = ojph_min(12, melp->k + 1);
    //       melp->threshold = 1 << mel_exp[melp->k];
    //     } else {
    //       melp->run += (int)remaining;
    //       remaining = 0;
    //     }
    //   }
    // }

    //////////////////////////////////////////////////////////////////////////
    // static inline void
    // mel_encode_significance(mel_struct* melp)
    // {
    //   int t = mel_exp[melp->k];
    //   mel_emit_bits(melp, melp->run & ((1u << t) - 1), t + 1);
    //   melp->run = 0;
    //   melp->k = ojph_max(0, melp->k - 1);
    //   melp->threshold = 1 << mel_exp[melp->k];
    // }

    /////////////////////////////////////////////////////////////////////////
    //
    /////////////////////////////////////////////////////////////////////////

    struct vlc_struct {
      //storage
      ui8* buf;      //pointer to data buffer
      ui32 pos;      //position of next writing within buf
      ui32 buf_size; //size of buffer, which we must not exceed

      int used_bits; //number of occupied bits in tmp
      ui64 tmp;       //temporary storage of coded bits
      bool last_greater_than_8F; //true if last byte us greater than 0x8F
    };

    //////////////////////////////////////////////////////////////////////////
    static inline void
    vlc_init(vlc_struct* vlcp, ui32 buffer_size, ui8* data)
    {
      vlcp->buf = data + buffer_size - 1; //points to last byte
      vlcp->pos = 1;                      //locations will be all -pos
      vlcp->buf_size = buffer_size;

      vlcp->buf[0] = 0xFF;
      vlcp->used_bits = 4;
      vlcp->tmp = 0xF;
      vlcp->last_greater_than_8F = true;
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    vlc_drain(vlc_struct* vlcp)
    {
      while (vlcp->used_bits >= 8) {
        int escape = (int)vlcp->last_greater_than_8F;
        int is_7f = (int)((vlcp->tmp & 0x7F) == 0x7F);
        int need_stuff = (escape & is_7f) != 0 ? 1 : 0;
        int bits = 8 - need_stuff;

        ui8 byte = (ui8)(vlcp->tmp & ((1u << bits) - 1));
        *(vlcp->buf - vlcp->pos) = byte;
        vlcp->pos++;
        vlcp->tmp >>= bits;
        vlcp->used_bits -= bits;
        vlcp->last_greater_than_8F = byte > 0x8F;
      }
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    vlc_encode(vlc_struct* vlcp, ui64 cwd, int cwd_len)
    {
      while (true) {
        int avail = 64 - vlcp->used_bits;
        if (likely(avail > 0 && cwd_len <= avail)) {
          vlcp->tmp |= cwd << vlcp->used_bits;
          vlcp->used_bits += cwd_len;
          return;
        }
        if (likely(avail > 0)) // available space smaller than needed
          vlcp->tmp |= cwd << vlcp->used_bits;
        vlcp->used_bits = 64;
        vlc_drain(vlcp);
        cwd >>= avail;
        cwd_len -= avail;
      }
    }

    //////////////////////////////////////////////////////////////////////////
    //
    //////////////////////////////////////////////////////////////////////////
    static inline void
    terminate_mel_vlc(mel_struct* melp, vlc_struct* vlcp)
    {
      if (melp->run > 0)
        mel_emit_bits(melp, 1, 1);

      if (vlcp->last_greater_than_8F && (vlcp->tmp & 0x7f) == 0x7f) {
        *(vlcp->buf - vlcp->pos) = 0x7f;
        vlcp->pos++;
        vlcp->tmp >>= 7;
        vlcp->used_bits -= 7;
      }

      melp->tmp = melp->tmp << melp->remaining_bits;
      int mel_mask = (0xFF << melp->remaining_bits) & 0xFF;
      int vlc_mask = 0xFF >> (8 - vlcp->used_bits);
      if ((mel_mask | vlc_mask) == 0)
        return;  //last mel byte cannot be 0xFF, since then
                 //melp->remaining_bits would be < 8
      if (melp->pos >= melp->buf_size)
        OJPH_ERROR(0x00020003, "mel encoder's buffer is full");
      ui8 vlcp_tmp = (ui8)vlcp->tmp;
      int fuse = melp->tmp | vlcp_tmp;
      if ( ( ((fuse ^ melp->tmp) & mel_mask)
           | ((fuse ^ vlcp_tmp) & vlc_mask) ) == 0
          && (fuse != 0xFF) && vlcp->pos > 1)
      {
        melp->buf[melp->pos++] = (ui8)fuse;
      }
      else
      {
        if (vlcp->pos >= vlcp->buf_size)
          OJPH_ERROR(0x00020004, "vlc encoder's buffer is full");
        melp->buf[melp->pos++] = (ui8)melp->tmp; //melp->tmp cannot be 0xFF
        *(vlcp->buf - vlcp->pos) = (ui8)vlcp_tmp;
        vlcp->pos++;
      }
    }

/////////////////////////////////////////////////////////////////////////
//
/////////////////////////////////////////////////////////////////////////

    struct ms_struct {
      //storage
      ui8* buf;        //pointer to data buffer
      ui32 pos;        //position of next writing within buf
      ui32 buf_size;   //size of buffer, which we must not exceed

      int used_bits;   //number of occupied bits in tmp
      ui64 tmp;        //temporary storage of coded bits (64-bit accumulator)
      bool last_was_ff;//true if the last written byte was 0xFF
    };

    //////////////////////////////////////////////////////////////////////////
    static inline void
    ms_init(ms_struct* msp, ui32 buffer_size, ui8* data)
    {
      msp->buf = data;
      msp->pos = 0;
      msp->buf_size = buffer_size;
      msp->used_bits = 0;
      msp->tmp = 0;
      msp->last_was_ff = false;
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    ms_drain(ms_struct* msp)
    {
      if (msp->last_was_ff) {
        if (msp->used_bits < 7)
          return;
        msp->buf[msp->pos++] = (ui8)(msp->tmp & 0x7F);
        msp->tmp >>= 7;
        msp->used_bits -= 7;
        msp->last_was_ff = false;
      }

      while (msp->used_bits >= 8) {
        int n_bytes = msp->used_bits >> 3;
        if (n_bytes > 8) n_bytes = 8;

        ui64 word = msp->tmp;
        ui64 valid_mask = (n_bytes < 8)
                        ? (1ULL << (n_bytes * 8)) - 1 : ~(ui64)0;

        ui64 w = ~word;
        ui64 ff_detect = (w - 0x0101010101010101ULL) & ~w
                       & 0x8080808080808080ULL;
        ff_detect &= valid_mask;

        if (likely(ff_detect == 0)) {
          memcpy(msp->buf + msp->pos, &word, (size_t)n_bytes);
          msp->pos += (ui32)n_bytes;
          if (n_bytes < 8)
            msp->tmp >>= (n_bytes * 8);
          else
            msp->tmp = 0;
          msp->used_bits -= n_bytes * 8;
        } else {
          int ff_pos = (int)(count_trailing_zeros(ff_detect) >> 3);
          int safe = ff_pos + 1;
          memcpy(msp->buf + msp->pos, &word, (size_t)safe);
          msp->pos += (ui32)safe;
          int bits = safe * 8;
          if (bits < 64)
            msp->tmp >>= bits;
          else
            msp->tmp = 0;
          msp->used_bits -= bits;

          if (msp->used_bits >= 7) {
            msp->buf[msp->pos++] = (ui8)(msp->tmp & 0x7F);
            msp->tmp >>= 7;
            msp->used_bits -= 7;
            msp->last_was_ff = false;
          } else {
            msp->last_was_ff = true;
            return;
          }
        }
      }
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    ms_encode_nodefer(ms_struct* msp, ui64 cwd, int cwd_len)
    {
      while (true) {
        int avail = 64 - msp->used_bits;
        if (likely(avail > 0 && cwd_len <= avail)) {
          msp->tmp |= cwd << msp->used_bits;
          msp->used_bits += cwd_len;
          return;
        }
        if (likely(avail > 0)) // available space smaller than needed
          msp->tmp |= cwd << msp->used_bits;
        msp->used_bits = 64;
        ms_drain(msp);
        cwd >>= avail;
        cwd_len -= avail;
      }
    }

    //////////////////////////////////////////////////////////////////////////
    // static inline void
    // ms_encode(ms_struct* msp, ui64 cwd, int cwd_len)
    // {
    //   int avail = 64 - msp->used_bits;
    //   if (likely(cwd_len <= avail)) {
    //     msp->tmp |= cwd << msp->used_bits;
    //     msp->used_bits += cwd_len;
    //   } else {
    //     msp->tmp |= (cwd & ((1ULL << avail) - 1)) << msp->used_bits;
    //     msp->used_bits = 64;
    //     ms_drain(msp);
    //     cwd >>= avail;
    //     cwd_len -= avail;
    //     msp->tmp |= cwd << msp->used_bits;
    //     msp->used_bits += cwd_len;
    //   }
    //   ms_drain(msp);
    // }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    ms_terminate(ms_struct* msp)
    {
      ms_drain(msp);
      if (msp->used_bits)
      {
        int max_bits = msp->last_was_ff ? 7 : 8;
        int t = max_bits - msp->used_bits;
        ui32 byte = (ui32)(msp->tmp & ((1ULL << msp->used_bits) - 1));
        byte |= (0xFFu & ((1u << t) - 1)) << msp->used_bits;
        if (byte != 0xFF)
        {
          if (msp->pos >= msp->buf_size)
            OJPH_ERROR(0x00020006, "magnitude sign encoder's buffer is full");
          msp->buf[msp->pos++] = (ui8)byte;
        }
      }
      else if (msp->last_was_ff)
        msp->pos--;
    }

    /////////////////////////////////////////////////////////////////////////
    // 256-bit vectors as pairs of 128-bit WASM SIMD registers
    /////////////////////////////////////////////////////////////////////////
    // The encoder kernels below follow the AVX2 encoder one-to-one; each
    // 8 x 32-bit vector is held as two v128_t registers, lo holding lanes
    // 0-3 and hi holding lanes 4-7.  The helpers reproduce the semantics of
    // the corresponding AVX2 intrinsics bit for bit, including the
    // per-128-bit-lane behaviour of unpack and the cross-lane permutes.

    struct v256 { v128_t lo, hi; };

    static inline v256 v256_make(v128_t lo, v128_t hi)
    { v256 r; r.lo = lo; r.hi = hi; return r; }

    static inline v256 v256_setzero_si256()
    { return v256_make(wasm_i32x4_splat(0), wasm_i32x4_splat(0)); }

    static inline v256 v256_set1_epi32(int a)
    { return v256_make(wasm_i32x4_splat(a), wasm_i32x4_splat(a)); }

    static inline v256 v256_loadu(const void* p)
    {
      const ui8* bp = (const ui8*)p;
      return v256_make(wasm_v128_load(bp), wasm_v128_load(bp + 16));
    }

    static inline void v256_storeu(void* p, v256 a)
    {
      ui8* bp = (ui8*)p;
      wasm_v128_store(bp, a.lo);
      wasm_v128_store(bp + 16, a.hi);
    }

    static inline v256 v256_add_epi32(v256 a, v256 b)
    { return v256_make(wasm_i32x4_add(a.lo, b.lo), wasm_i32x4_add(a.hi, b.hi)); }

    static inline v256 v256_sub_epi32(v256 a, v256 b)
    { return v256_make(wasm_i32x4_sub(a.lo, b.lo), wasm_i32x4_sub(a.hi, b.hi)); }

    static inline v256 v256_and_si256(v256 a, v256 b)
    { return v256_make(wasm_v128_and(a.lo, b.lo), wasm_v128_and(a.hi, b.hi)); }

    // (~a) & b, as _mm256_andnot_si256
    static inline v256 v256_andnot_si256(v256 a, v256 b)
    {
      return v256_make(wasm_v128_andnot(b.lo, a.lo),
                       wasm_v128_andnot(b.hi, a.hi));
    }

    static inline v256 v256_or_si256(v256 a, v256 b)
    { return v256_make(wasm_v128_or(a.lo, b.lo), wasm_v128_or(a.hi, b.hi)); }

    static inline v256 v256_xor_si256(v256 a, v256 b)
    { return v256_make(wasm_v128_xor(a.lo, b.lo), wasm_v128_xor(a.hi, b.hi)); }

    // AVX2 shifts by a count of 32 or more give zero; WASM shifts take the
    // count modulo 32, hence the explicit check.
    static inline v256 v256_srli_epi32(v256 a, int n)
    {
      if ((unsigned)n > 31) return v256_setzero_si256();
      return v256_make(wasm_u32x4_shr(a.lo, (ui32)n),
                       wasm_u32x4_shr(a.hi, (ui32)n));
    }

    static inline v256 v256_slli_epi32(v256 a, int n)
    {
      if ((unsigned)n > 31) return v256_setzero_si256();
      return v256_make(wasm_i32x4_shl(a.lo, (ui32)n),
                       wasm_i32x4_shl(a.hi, (ui32)n));
    }

    static inline v256 v256_cmpeq_epi32(v256 a, v256 b)
    { return v256_make(wasm_i32x4_eq(a.lo, b.lo), wasm_i32x4_eq(a.hi, b.hi)); }

    static inline v256 v256_cmpgt_epi32(v256 a, v256 b)
    { return v256_make(wasm_i32x4_gt(a.lo, b.lo), wasm_i32x4_gt(a.hi, b.hi)); }

    static inline v256 v256_max_epi32(v256 a, v256 b)
    { return v256_make(wasm_i32x4_max(a.lo, b.lo), wasm_i32x4_max(a.hi, b.hi)); }

    static inline v256 v256_min_epi32(v256 a, v256 b)
    { return v256_make(wasm_i32x4_min(a.lo, b.lo), wasm_i32x4_min(a.hi, b.hi)); }

    static inline v256 v256_min_epi16(v256 a, v256 b)
    { return v256_make(wasm_i16x8_min(a.lo, b.lo), wasm_i16x8_min(a.hi, b.hi)); }

    static inline v256 v256_subs_epu16(v256 a, v256 b)
    {
      return v256_make(wasm_u16x8_sub_sat(a.lo, b.lo),
                       wasm_u16x8_sub_sat(a.hi, b.hi));
    }

    // bit pattern of the float conversion, as
    // _mm256_castps_si256(_mm256_cvtepi32_ps(v)); both round to nearest
    static inline v256 v256_cvtepi32_ps_bits(v256 a)
    {
      return v256_make(wasm_f32x4_convert_i32x4(a.lo),
                       wasm_f32x4_convert_i32x4(a.hi));
    }

    // unpack operations work within each 128-bit half, as in AVX2
    static inline v256 v256_unpacklo_epi32(v256 a, v256 b)
    {
      return v256_make(wasm_i32x4_shuffle(a.lo, b.lo, 0, 4, 1, 5),
                       wasm_i32x4_shuffle(a.hi, b.hi, 0, 4, 1, 5));
    }

    static inline v256 v256_unpackhi_epi32(v256 a, v256 b)
    {
      return v256_make(wasm_i32x4_shuffle(a.lo, b.lo, 2, 6, 3, 7),
                       wasm_i32x4_shuffle(a.hi, b.hi, 2, 6, 3, 7));
    }

    static inline v256 v256_unpacklo_epi64(v256 a, v256 b)
    {
      return v256_make(wasm_i64x2_shuffle(a.lo, b.lo, 0, 2),
                       wasm_i64x2_shuffle(a.hi, b.hi, 0, 2));
    }

    static inline v256 v256_unpackhi_epi64(v256 a, v256 b)
    {
      return v256_make(wasm_i64x2_shuffle(a.lo, b.lo, 1, 3),
                       wasm_i64x2_shuffle(a.hi, b.hi, 1, 3));
    }

    // _mm256_permute2x128_si256 without the zeroing bits, which are unused
    template<int IMM>
    static inline v256 v256_permute2x128(v256 a, v256 b)
    {
      const v128_t s[4] = { a.lo, a.hi, b.lo, b.hi };
      return v256_make(s[IMM & 3], s[(IMM >> 4) & 3]);
    }

    // _mm256_permutevar8x32_epi32(a, _mm256_set_epi32(7,5,3,1,6,4,2,0))
    static inline v256 v256_permute_even_odd(v256 a)
    {
      return v256_make(wasm_i32x4_shuffle(a.lo, a.hi, 0, 2, 4, 6),
                       wasm_i32x4_shuffle(a.lo, a.hi, 1, 3, 5, 7));
    }

    // _mm256_permutevar8x32_epi32(a, right_shift), where
    // right_shift = _mm256_set_epi32(0, 7, 6, 5, 4, 3, 2, 1)
    static inline v256 v256_permute_right(v256 a)
    {
      return v256_make(wasm_i32x4_shuffle(a.lo, a.hi, 1, 2, 3, 4),
                       wasm_i32x4_shuffle(a.hi, a.lo, 1, 2, 3, 4));
    }

    // _mm256_permutevar8x32_epi32(a, left_shift), where
    // left_shift = _mm256_set_epi32(6, 5, 4, 3, 2, 1, 0, 7)
    static inline v256 v256_permute_left(v256 a)
    {
      return v256_make(wasm_i32x4_shuffle(a.hi, a.lo, 3, 4, 5, 6),
                       wasm_i32x4_shuffle(a.lo, a.hi, 3, 4, 5, 6));
    }

    template<int N>
    static inline v256 v256_insert_epi32(v256 a, int v)
    {
      if (N < 4) a.lo = wasm_i32x4_replace_lane(a.lo, N & 3, v);
      else       a.hi = wasm_i32x4_replace_lane(a.hi, N & 3, v);
      return a;
    }

    template<int N>
    static inline int v256_extract_epi32(v256 a)
    {
      if (N < 4) return wasm_i32x4_extract_lane(a.lo, N & 3);
      else       return wasm_i32x4_extract_lane(a.hi, N & 3);
    }

    // lanes 6 and 7 of a are replaced by lanes 0 and 1 of b
    static inline v256 v256_insert_lo64_to_lane3(v256 a, v256 b)
    {
      a.hi = wasm_i64x2_replace_lane(a.hi, 1, wasm_i64x2_extract_lane(b.lo, 0));
      return a;
    }

    static inline int v256_cvtsi256_si32(v256 a)
    { return wasm_i32x4_extract_lane(a.lo, 0); }

    // one byte per bit, lanes 0-15 from lo and 16-31 from hi
    static inline int v256_movemask_epi8(v256 a)
    {
      ui32 lo = (ui32)wasm_i8x16_bitmask(a.lo);
      ui32 hi = (ui32)wasm_i8x16_bitmask(a.hi);
      return (int)(lo | (hi << 16));
    }

    // per-lane variable left shift; counts above 31 give zero, as in AVX2
    static inline v256 v256_sllv_epi32(v256 a, v256 count)
    {
      ui32 av[8], cv[8];
      v256_storeu(av, a);
      v256_storeu(cv, count);
      for (int i = 0; i < 8; ++i)
        av[i] = cv[i] > 31 ? 0 : av[i] << cv[i];
      return v256_loadu(av);
    }

    // WASM SIMD has no gather; the eight table look-ups are done in scalar
    static inline v256 v256_gather_epi32(const ui32* tbl, v256 idx)
    {
      ui32 iv[8];
      v256_storeu(iv, idx);
      return v256_make(
        wasm_u32x4_make(tbl[iv[0]], tbl[iv[1]], tbl[iv[2]], tbl[iv[3]]),
        wasm_u32x4_make(tbl[iv[4]], tbl[iv[5]], tbl[iv[6]], tbl[iv[7]]));
    }



// https://stackoverflow.com/a/58827596
inline v256 v256_lzcnt_epi32(v256 v) {
    // prevent value from being rounded up to the next power of two
    v = v256_andnot_si256(v256_srli_epi32(v, 8), v);  // keep 8 MSB

    v = v256_cvtepi32_ps_bits(v);    // convert an integer to float
    v = v256_srli_epi32(v, 23);                   // shift down the exponent
    v = v256_subs_epu16(v256_set1_epi32(158), v);  // undo bias
    v = v256_min_epi16(v, v256_set1_epi32(32));    // clamp at 32

    return v;
}

inline v256 v256_cmpneq_epi32(v256 v, v256 v2) {
    return v256_xor_si256(v256_cmpeq_epi32(v, v2), v256_set1_epi32((int32_t)0xffffffff));
}

static void proc_pixel(v256 *src_vec, ui32 p,
                       v256 *eq_vec, v256 *s_vec,
                       v256 &rho_vec, v256 &e_qmax_vec)
{
    v256 val_vec[4];
    v256 _eq_vec[4];
    v256 _s_vec[4];
    v256 _rho_vec[4];

    for (ui32 i = 0; i < 4; ++i) {
        /* val = t + t; //multiply by 2 and get rid of sign */
        val_vec[i] = v256_add_epi32(src_vec[i], src_vec[i]);

        /* val >>= p;  // 2 \mu_p + x */
        val_vec[i] = v256_srli_epi32(val_vec[i], (int)p);

        /* val &= ~1u; // 2 \mu_p */
        val_vec[i] = v256_and_si256(val_vec[i], v256_set1_epi32((int)~1u));

        /* if (val) { */
        const v256 val_notmask = v256_cmpneq_epi32(val_vec[i], v256_setzero_si256());

        /*   rho[i] = 1 << i;
         *   rho is processed below.
         */

        /*   e_q[i] = 32 - (int)count_leading_ZEROs(--val); //2\mu_p - 1 */
        val_vec[i] = v256_sub_epi32(val_vec[i], v256_set1_epi32(1));
        _eq_vec[i] = v256_lzcnt_epi32(val_vec[i]);
        _eq_vec[i] = v256_sub_epi32(v256_set1_epi32(32), _eq_vec[i]);

        /*   e_qmax[i] = ojph_max(e_qmax[i], e_q[j]);
         *   e_qmax is processed below
         */

        /*   s[0] = --val + (t >> 31); //v_n = 2(\mu_p-1) + s_n */
        val_vec[i] = v256_sub_epi32(val_vec[i], v256_set1_epi32(1));
        _s_vec[i] = v256_srli_epi32(src_vec[i], 31);
        _s_vec[i] = v256_add_epi32(_s_vec[i], val_vec[i]);

        _eq_vec[i] = v256_and_si256(_eq_vec[i], val_notmask);
        _s_vec[i] = v256_and_si256(_s_vec[i], val_notmask);
        val_vec[i] = v256_srli_epi32(val_notmask, 31);
        /* } */
    }

    // v256_permute_even_odd() is the AVX2 permute with
    // idx = _mm256_set_epi32(7, 5, 3, 1, 6, 4, 2, 0)

    /* Reorder from
     * *_vec[0]:[0, 0], [0, 1], [0, 2], [0, 3], [0, 4], [0, 5], [0, 6], [0, 7]
     * *_vec[1]:[1, 0], [1, 1], [1, 2], [1, 3], [1, 4], [1, 5],.[1, 6], [1, 7]
     * *_vec[2]:[0, 8], [0, 9], [0,10], [0,11], [0,12], [0,13], [0,14], [0,15]
     * *_vec[3]:[1, 8], [1, 9], [1,10], [1,11], [1,12], [1,13], [1,14], [1,15]
     * to
     * *_vec[0]:[0, 0], [0, 2], [0, 4], [0, 6], [0, 8], [0,10], [0,12], [0,14]
     * *_vec[1]:[1, 0], [1, 2], [1, 4], [1, 6], [1, 8], [1,10], [1,12], [1,14]
     * *_vec[2]:[0, 1], [0, 3], [0, 5], [0, 7], [0, 9], [0,11], [0,13], [0,15]
     * *_vec[3]:[1, 1], [1, 3], [1, 5], [1, 7], [1, 9], [1,11], [1,13], [1,15]
     */
    v256 tmp1, tmp2;
    for (ui32 i = 0; i < 2; ++i) {
        tmp1 = v256_permute_even_odd(_eq_vec[0 + i]);
        tmp2 = v256_permute_even_odd(_eq_vec[2 + i]);
        eq_vec[0 + i] = v256_permute2x128<(0 << 0) + (2 << 4)>(tmp1, tmp2);
        eq_vec[2 + i] = v256_permute2x128<(1 << 0) + (3 << 4)>(tmp1, tmp2);

        tmp1 = v256_permute_even_odd(_s_vec[0 + i]);
        tmp2 = v256_permute_even_odd(_s_vec[2 + i]);
        s_vec[0 + i] = v256_permute2x128<(0 << 0) + (2 << 4)>(tmp1, tmp2);
        s_vec[2 + i] = v256_permute2x128<(1 << 0) + (3 << 4)>(tmp1, tmp2);

        tmp1 = v256_permute_even_odd(val_vec[0 + i]);
        tmp2 = v256_permute_even_odd(val_vec[2 + i]);
        _rho_vec[0 + i] = v256_permute2x128<(0 << 0) + (2 << 4)>(tmp1, tmp2);
        _rho_vec[2 + i] = v256_permute2x128<(1 << 0) + (3 << 4)>(tmp1, tmp2);
    }

    e_qmax_vec = v256_max_epi32(eq_vec[0], eq_vec[1]);
    e_qmax_vec = v256_max_epi32(e_qmax_vec, eq_vec[2]);
    e_qmax_vec = v256_max_epi32(e_qmax_vec, eq_vec[3]);
    _rho_vec[1] = v256_slli_epi32(_rho_vec[1], 1);
    _rho_vec[2] = v256_slli_epi32(_rho_vec[2], 2);
    _rho_vec[3] = v256_slli_epi32(_rho_vec[3], 3);
    rho_vec = v256_or_si256(_rho_vec[0], _rho_vec[1]);
    rho_vec = v256_or_si256(rho_vec, _rho_vec[2]);
    rho_vec = v256_or_si256(rho_vec, _rho_vec[3]);
}

/* from [0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, ...]
 *      [0x10, 0x11, 0x12, 0x13, 0x14, 0x15, 0x16, 0x17, ...]
 *      [0x20, 0x21, 0x22, 0x23, 0x24, 0x25, 0x26, 0x27, ...]
 *      [0x30, 0x31, 0x32, 0x33, 0x34, 0x35, 0x36, 0x37, ...]
 *
 * to   [0x00, 0x10, 0x20, 0x30, 0x01, 0x11, 0x21, 0x31,
 *       0x02, 0x12, 0x22, 0x32, 0x03, 0x13, 0x23, 0x33]
 *
 *      [0x04, 0x14, 0x24, 0x34, 0x05, 0x15, 0x25, 0x35,
 *       0x06, 0x16, 0x26, 0x36, 0x07, 0x17, 0x27, 0x37]
 *
 *      [..]
 */
static void rotate_matrix(v256 *matrix)
{
    v256 tmp1 = v256_unpacklo_epi32(matrix[0], matrix[1]);
    v256 tmp2 = v256_unpacklo_epi32(matrix[2], matrix[3]);
    v256 tmp3 = v256_unpackhi_epi32(matrix[0], matrix[1]);
    v256 tmp4 = v256_unpackhi_epi32(matrix[2], matrix[3]);

    matrix[0] = v256_unpacklo_epi64(tmp1, tmp2);
    matrix[1] = v256_unpacklo_epi64(tmp3, tmp4);
    matrix[2] = v256_unpackhi_epi64(tmp1, tmp2);
    matrix[3] = v256_unpackhi_epi64(tmp3, tmp4);

    tmp1 = v256_permute2x128<0x20>(matrix[0], matrix[2]);
    matrix[2] = v256_permute2x128<0x31>(matrix[0], matrix[2]);
    matrix[0] = tmp1;

    tmp1 = v256_permute2x128<0x20>(matrix[1], matrix[3]);
    matrix[3] = v256_permute2x128<0x31>(matrix[1], matrix[3]);
    matrix[1] = tmp1;
}

static void proc_ms_encode(ms_struct *msp,
                           v256 &tuple_vec,
                           v256 &uq_vec,
                           v256 &rho_vec,
                           v256 *s_vec)
{
    v256 m_vec[4];

    /* Prepare parameters for ms_encode */
    /* m = (rho[i] & 1) ? Uq[i] - ((tuple[i] & 1) >> 0) : 0; */
    auto tmp = v256_and_si256(tuple_vec, v256_set1_epi32(1));
    tmp = v256_sub_epi32(uq_vec, tmp);
    auto tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(1));
    auto mask = v256_cmpneq_epi32(tmp1, v256_setzero_si256());
    m_vec[0] = v256_and_si256(mask, tmp);

    /* m = (rho[i] & 2) ? Uq[i] - ((tuple[i] & 2) >> 1) : 0; */
    tmp = v256_and_si256(tuple_vec, v256_set1_epi32(2));
    tmp = v256_srli_epi32(tmp, 1);
    tmp = v256_sub_epi32(uq_vec, tmp);
    tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(2));
    mask = v256_cmpneq_epi32(tmp1, v256_setzero_si256());
    m_vec[1] = v256_and_si256(mask, tmp);

    /* m = (rho[i] & 4) ? Uq[i] - ((tuple[i] & 4) >> 2) : 0; */
    tmp = v256_and_si256(tuple_vec, v256_set1_epi32(4));
    tmp = v256_srli_epi32(tmp, 2);
    tmp = v256_sub_epi32(uq_vec, tmp);
    tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(4));
    mask = v256_cmpneq_epi32(tmp1, v256_setzero_si256());
    m_vec[2] = v256_and_si256(mask, tmp);

    /* m = (rho[i] & 8) ? Uq[i] - ((tuple[i] & 8) >> 3) : 0; */
    tmp = v256_and_si256(tuple_vec, v256_set1_epi32(8));
    tmp = v256_srli_epi32(tmp, 3);
    tmp = v256_sub_epi32(uq_vec, tmp);
    tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(8));
    mask = v256_cmpneq_epi32(tmp1, v256_setzero_si256());
    m_vec[3] = v256_and_si256(mask, tmp);

    rotate_matrix(m_vec);
    rotate_matrix(s_vec);

    ui32 cwd[8];
    int cwd_len[8];

    /* Each iteration process 8 bytes * 2 lines */
    for (ui32 i = 0; i < 4; ++i) {
        /* cwd = s[i * 4 + 0] & ((1U << m) - 1)
         * cwd_len = m
         */
        v256_storeu(cwd_len, m_vec[i]);
        tmp = v256_sllv_epi32(v256_set1_epi32(1), m_vec[i]);
        tmp = v256_sub_epi32(tmp, v256_set1_epi32(1));
        tmp = v256_and_si256(tmp, s_vec[i]);
        v256_storeu(cwd, tmp);

        for (ui32 j = 0; j < 4; j += 2) {
            ui32 idx0 = j * 2;
            ui64 _cwd     = cwd[idx0];
            int  _cwd_len = cwd_len[idx0];
            _cwd     |= ((ui64)cwd[idx0 + 1]) << _cwd_len;
            _cwd_len += cwd_len[idx0 + 1];

            ui32 idx1 = (j + 1) * 2;
            int len1 = cwd_len[idx1] + cwd_len[idx1 + 1];
            if (likely(_cwd_len + len1 <= 64)) {
                _cwd     |= ((ui64)cwd[idx1]) << _cwd_len;
                _cwd_len += cwd_len[idx1];
                _cwd     |= ((ui64)cwd[idx1 + 1]) << _cwd_len;
                _cwd_len += cwd_len[idx1 + 1];
                ms_encode_nodefer(msp, _cwd, _cwd_len);
            } else {
                ms_encode_nodefer(msp, _cwd, _cwd_len);
                _cwd     = cwd[idx1];
                _cwd_len = cwd_len[idx1];
                _cwd     |= ((ui64)cwd[idx1 + 1]) << _cwd_len;
                _cwd_len += cwd_len[idx1 + 1];
                ms_encode_nodefer(msp, _cwd, _cwd_len);
            }
        }
    }
    ms_drain(msp);
}

static v256 cal_eps_vec(v256 *eq_vec, v256 &u_q_vec,
                           v256 &e_qmax_vec)
{
    /* if (u_q[i] > 0) {
     *     eps[i] |= (e_q[i * 4 + 0] == e_qmax[i]);
     *     eps[i] |= (e_q[i * 4 + 1] == e_qmax[i]) << 1;
     *     eps[i] |= (e_q[i * 4 + 2] == e_qmax[i]) << 2;
     *     eps[i] |= (e_q[i * 4 + 3] == e_qmax[i]) << 3;
     * }
     */
    auto u_q_mask = v256_cmpgt_epi32(u_q_vec, v256_setzero_si256());

    auto mask = v256_cmpeq_epi32(eq_vec[0], e_qmax_vec);
    auto eps_vec = v256_srli_epi32(mask, 31);

    mask = v256_cmpeq_epi32(eq_vec[1], e_qmax_vec);
    auto tmp = v256_srli_epi32(mask, 31);
    tmp = v256_slli_epi32(tmp, 1);
    eps_vec = v256_or_si256(eps_vec, tmp);

    mask = v256_cmpeq_epi32(eq_vec[2], e_qmax_vec);
    tmp = v256_srli_epi32(mask, 31);
    tmp = v256_slli_epi32(tmp, 2);
    eps_vec = v256_or_si256(eps_vec, tmp);

    mask = v256_cmpeq_epi32(eq_vec[3], e_qmax_vec);
    tmp = v256_srli_epi32(mask, 31);
    tmp = v256_slli_epi32(tmp, 3);
    eps_vec = v256_or_si256(eps_vec, tmp);

    return  v256_and_si256(u_q_mask, eps_vec);
}

static void update_lep(ui32 x, v256 &prev_e_val_vec,
                       v256 *eq_vec, v256 *e_val_vec)
{
    /* lep[0] = ojph_max(lep[0], (ui8)e_q[1]); lep++;
     * lep[0] = (ui8)e_q[3];
     * Compare e_q[1] with e_q[3] of the prevous round.
     */
    auto tmp = v256_permute_left(eq_vec[3]);
    tmp = v256_insert_epi32<0>(tmp, v256_cvtsi256_si32(prev_e_val_vec));
    prev_e_val_vec = v256_insert_epi32<0>(v256_setzero_si256(), v256_extract_epi32<7>(eq_vec[3]));
    e_val_vec[x] = v256_max_epi32(eq_vec[1], tmp);
}


static void update_lcxp(ui32 x, v256 &prev_cx_val_vec,
                        v256 &rho_vec, v256 *cx_val_vec)
{
    /* lcxp[0] = (ui8)(lcxp[0] | (ui8)((rho[0] & 2) >> 1)); lcxp++;
     * lcxp[0] = (ui8)((rho[0] & 8) >> 3);
     * Or (rho[0] & 2) and (rho[0] of the previous round & 8).
     */
    auto tmp = v256_permute_left(rho_vec);
    tmp = v256_insert_epi32<0>(tmp, v256_cvtsi256_si32(prev_cx_val_vec));
    prev_cx_val_vec = v256_insert_epi32<0>(v256_setzero_si256(), v256_extract_epi32<7>(rho_vec));

    tmp = v256_and_si256(tmp, v256_set1_epi32(8));
    tmp = v256_srli_epi32(tmp, 3);

    auto tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(2));
    tmp1 = v256_srli_epi32(tmp1, 1);
    cx_val_vec[x] = v256_or_si256(tmp, tmp1);
}

static v256 cal_tuple(v256 &cq_vec, v256 &rho_vec,
                         v256 &eps_vec, ui32 *vlc_tbl)
{
    /* tuple[i] = vlc_tbl1[(c_q[i] << 8) + (rho[i] << 4) + eps[i]]; */
    auto tmp = v256_slli_epi32(cq_vec, 8);
    auto tmp1 = v256_slli_epi32(rho_vec, 4);
    tmp = v256_add_epi32(tmp, tmp1);
    tmp = v256_add_epi32(tmp, eps_vec);
    return v256_gather_epi32(vlc_tbl, tmp);
}

static v256 proc_cq1(ui32 x, v256 *cx_val_vec, v256 &rho_vec)
{
    ojph_unused(x);
    ojph_unused(cx_val_vec);

    /* c_q[i + 1] = (rho[i] >> 1) | (rho[i] & 1); */
    auto tmp = v256_srli_epi32(rho_vec, 1);
    auto tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(1));
    return v256_or_si256(tmp, tmp1);
}

static v256 proc_cq2(ui32 x, v256 *cx_val_vec, v256 &rho_vec)
{
    // c_q[i + 1] = (lcxp[i + 1] + (lcxp[i + 2] << 2))
    //            | (((rho[i] & 4) >> 1) | ((rho[i] & 8) >> 2));
    auto lcxp1_vec = v256_permute_right(cx_val_vec[x]);
    auto tmp = v256_permute_right(lcxp1_vec);

    tmp = v256_insert_lo64_to_lane3(tmp, cx_val_vec[x + 1]);
    tmp = v256_slli_epi32(tmp, 2);
    auto tmp1 = v256_insert_epi32<7>(lcxp1_vec,
      v256_cvtsi256_si32(cx_val_vec[x + 1]));
    tmp = v256_add_epi32(tmp1, tmp);

    tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(4));
    tmp1 = v256_srli_epi32(tmp1, 1);
    tmp = v256_or_si256(tmp, tmp1);

    tmp1 = v256_and_si256(rho_vec, v256_set1_epi32(8));
    tmp1 = v256_srli_epi32(tmp1, 2);

    return v256_or_si256(tmp, tmp1);
}

static void proc_mel_encode1(mel_struct *melp, v256 &cq_vec,
                             v256 &rho_vec, v256 u_q_vec, ui32 ignore)
{
    int32_t mel_need_encode[8];
    int32_t mel_need_encode2[8];
    int32_t mel_bit[8];
    int32_t mel_bit2[8];
    /* Prepare mel_encode params */
    /* if (c_q[i] == 0) { */
    v256_storeu(mel_need_encode, v256_cmpeq_epi32(cq_vec, v256_setzero_si256()));
    /*   mel_encode(&mel, rho[i] != 0); */
    v256_storeu(mel_bit, v256_srli_epi32(v256_cmpneq_epi32(rho_vec, v256_setzero_si256()), 31));
    /* } */

    /*   mel_encode(&mel, ojph_min(u_q[i], u_q[i + 1]) > 2); */
    auto tmp = v256_permute_right(u_q_vec);
    auto tmp1 = v256_min_epi32(u_q_vec, tmp);
    v256_storeu(mel_bit2, v256_srli_epi32(v256_cmpgt_epi32(tmp1, v256_set1_epi32(2)), 31));

    /* if (u_q[i] > 0 && u_q[i + 1] > 0) { } */
    auto need_encode2 = v256_cmpgt_epi32(u_q_vec, v256_setzero_si256());
    v256_storeu(mel_need_encode2, v256_and_si256(need_encode2, v256_cmpgt_epi32(tmp, v256_setzero_si256())));

    ui32 i_max = 8 - (ignore / 2);

    for (ui32 i = 0; i < i_max; i += 2) {
        if (mel_need_encode[i]) {
            mel_encode(melp, mel_bit[i]);
        }

        if (i + 1 < i_max) {
            if (mel_need_encode[i + 1]) {
                mel_encode(melp, mel_bit[i + 1]);
            }
        }

        if (mel_need_encode2[i]) {
            mel_encode(melp, mel_bit2[i]);
        }
    }
}

static void proc_mel_encode2(mel_struct *melp, v256 &cq_vec,
                             v256 &rho_vec, v256 u_q_vec, ui32 ignore)
{
    ojph_unused(u_q_vec);

    v256 need = v256_cmpeq_epi32(cq_vec, v256_setzero_si256());
    ui32 mask = (ui32)v256_movemask_epi8(need);
    mask &= 0x88888888;

    ui32 i_max = 8 - (ignore / 2);
    if (i_max < 8)
        mask &= (1u << (i_max * 4)) - 1;

    if (mask == 0)
        return;

    int32_t mel_bit[8];
    v256_storeu(mel_bit,
        v256_srli_epi32(v256_cmpneq_epi32(rho_vec, v256_setzero_si256()), 31));

    while (mask) {
        ui32 bit_pos = (ui32)count_trailing_zeros(mask);
        ui32 i = bit_pos / 4;
        mel_encode(melp, mel_bit[i]);
        mask &= mask - 1;
    }
}

using fn_proc_mel_encode = void (*)(mel_struct *, v256 &, v256 &,
                                    v256, ui32);

static inline void
build_vlc_uvlc_pair(ui32 *tuple, ui32 *u_q, ui32 i,
                    const ui32 *uvlc_tbl, ui64 &val, int &size)
{
    val = tuple[i + 0] >> 4;
    size = tuple[i + 0] & 7;

    val |= (ui64)(tuple[i + 1] >> 4) << size;
    size += tuple[i + 1] & 7;

    ui32 entry = uvlc_tbl[u_q[i] * 33 + u_q[i + 1]];
    val |= (ui64)(entry >> 5) << size;
    size += entry & 0x1F;
}

static void proc_vlc_encode(vlc_struct *vlcp, ui32 *tuple,
                            ui32 *u_q, ui32 ignore, const ui32 *uvlc_tbl)
{
    ui32 i_max = 8 - (ignore / 2);

    ui32 i = 0;
    for (; i + 2 < i_max; i += 4) {
        ui64 val1; int size1;
        build_vlc_uvlc_pair(tuple, u_q, i, uvlc_tbl, val1, size1);
        ui64 val2; int size2;
        build_vlc_uvlc_pair(tuple, u_q, i + 2, uvlc_tbl, val2, size2);
        vlc_encode(vlcp, val1 | (val2 << size1), size1 + size2);
    }
    if (i < i_max) {
        ui64 val; int size;
        build_vlc_uvlc_pair(tuple, u_q, i, uvlc_tbl, val, size);
        vlc_encode(vlcp, val, size);
    }
}

template<int PASS>
OJPH_FORCE_INLINE void encode_x_loop(
    ui32 *sp, ui32 stride, ui32 height, ui32 y,
    ui32 n_loop, ui32 _width, ui32 ignore, ui32 p,
    mel_struct &mel, vlc_struct &vlc, ms_struct &ms,
    v256 *e_val_vec, v256 &prev_e_val_vec,
    v256 *cx_val_vec, v256 &prev_cx_val_vec,
    ui32 &prev_cq)
{
    ui32 *vlc_tbl = (PASS == 1) ? vlc_tbl0 : vlc_tbl1;

    v256 tmp, tmp1;
    v256 eq_vec[4];
    v256 s_vec[4];
    v256 src_vec[4];

    /* 16 bytes per iteration */
    for (ui32 x = 0; x < n_loop; ++x) {

        /* t = sp[i]; */
        if ((x == (n_loop - 1)) && (_width % 16)) {
            ui32 tmp_buf[16] = { 0 };
            memcpy(tmp_buf, sp, (_width % 16) * sizeof(ui32));
            src_vec[0] = v256_loadu((tmp_buf));
            src_vec[2] = v256_loadu((tmp_buf + 8));
            if (y + 1 < height) {
                memcpy(tmp_buf, sp + stride, (_width % 16) * sizeof(ui32));
                src_vec[1] = v256_loadu((tmp_buf));
                src_vec[3] = v256_loadu((tmp_buf + 8));
            }
            else {
                src_vec[1] = v256_setzero_si256();
                src_vec[3] = v256_setzero_si256();
            }
        }
        else {
            src_vec[0] = v256_loadu((sp));
            src_vec[2] = v256_loadu((sp + 8));

            if (y + 1 < height) {
                src_vec[1] = v256_loadu((sp + stride));
                src_vec[3] = v256_loadu((sp + 8 + stride));
            }
            else {
                src_vec[1] = v256_setzero_si256();
                src_vec[3] = v256_setzero_si256();
            }
            sp += 16;
        }

        v256 rho_vec, e_qmax_vec;
        proc_pixel(src_vec, p, eq_vec, s_vec, rho_vec, e_qmax_vec);

        // max_e[(i + 1) % num] = ojph_max(lep[i + 1], lep[i + 2]) - 1;
        tmp = v256_permute_right(e_val_vec[x]);
        tmp = v256_insert_epi32<7>(tmp, v256_cvtsi256_si32(e_val_vec[x + 1]));

        auto max_e_vec = v256_max_epi32(tmp, e_val_vec[x]);
        max_e_vec = v256_sub_epi32(max_e_vec, v256_set1_epi32(1));

        // kappa[i] = (rho[i] & (rho[i] - 1)) ? ojph_max(1, max_e[i]) : 1;
        tmp = v256_max_epi32(max_e_vec, v256_set1_epi32(1));
        tmp1 = v256_sub_epi32(rho_vec, v256_set1_epi32(1));
        tmp1 = v256_and_si256(rho_vec, tmp1);

        auto cmp = v256_cmpeq_epi32(tmp1, v256_setzero_si256());
        auto kappa_vec1_ = v256_and_si256(cmp, v256_set1_epi32(1));
        auto kappa_vec2_ = v256_and_si256(v256_xor_si256(cmp, v256_set1_epi32((int32_t)0xffffffff)), tmp);
        const v256 kappa_vec = v256_max_epi32(kappa_vec1_, kappa_vec2_);

        if (PASS == 1)
            tmp = proc_cq1(x, cx_val_vec, rho_vec);
        else
            tmp = proc_cq2(x, cx_val_vec, rho_vec);

        auto cq_vec = v256_permute_left(tmp);
        ui32 cq0 = prev_cq;
        cq_vec = v256_insert_epi32<0>(cq_vec, (int)cq0);
        prev_cq = (ui32)v256_extract_epi32<7>(tmp);

        update_lep(x, prev_e_val_vec, eq_vec, e_val_vec);
        update_lcxp(x, prev_cx_val_vec, rho_vec, cx_val_vec);

        /* Uq[i] = ojph_max(e_qmax[i], kappa[i]); */
        /* u_q[i] = Uq[i] - kappa[i]; */
        auto uq_vec = v256_max_epi32(kappa_vec, e_qmax_vec);
        auto u_q_vec = v256_sub_epi32(uq_vec, kappa_vec);

        auto eps_vec = cal_eps_vec(eq_vec, u_q_vec, e_qmax_vec);
        v256 tuple_vec = cal_tuple(cq_vec, rho_vec, eps_vec, vlc_tbl);
        ui32 _ignore = ((n_loop - 1) == x) ? ignore : 0;

        if (PASS == 1)
            proc_mel_encode1(&mel, cq_vec, rho_vec, u_q_vec, _ignore);
        else
            proc_mel_encode2(&mel, cq_vec, rho_vec, u_q_vec, _ignore);

        proc_ms_encode(&ms, tuple_vec, uq_vec, rho_vec, s_vec);

        ui32 u_q[10];
        ui32 tuple[10];
        tuple_vec = v256_srli_epi32(tuple_vec, 4);
        v256_storeu(tuple, tuple_vec);
        v256_storeu(u_q, u_q_vec);
        {
          ui32 i_max = 8 - (_ignore / 2);
          if (i_max & 1) { tuple[i_max] = 0; u_q[i_max] = 0; }
          tuple[8] = 0; u_q[8] = 0;
        }
        proc_vlc_encode(&vlc, tuple, u_q, _ignore,
            (PASS == 1) ? uvlc_tbl_pair1 : uvlc_tbl_pair2);
    }
}

void ojph_encode_codeblock_wasm(ui32* buf, ui32 missing_msbs,
                                ui32 num_passes, ui32 _width, ui32 height,
                                ui32 stride, ui32* lengths,
                                ojph::mem_elastic_allocator *elastic,
                                ojph::coded_lists *& coded)
{
    ojph_unused(num_passes);                      //currently not used

    ui32 width = (_width + 15) & ~15u;
    ui32 ignore = width - _width;
    const int ms_size = (16384 * 16 + 14) / 15; //more than enough
    const int mel_vlc_size = 3072;              //more than enough
    const int mel_size = 192;
    const int vlc_size = mel_vlc_size - mel_size;

    ui8 ms_buf[ms_size];
    ui8 mel_vlc_buf[mel_vlc_size];
    ui8 *mel_buf = mel_vlc_buf;
    ui8 *vlc_buf = mel_vlc_buf + mel_size;

    mel_struct mel;
    mel_init(&mel, mel_size, mel_buf);
    vlc_struct vlc;
    vlc_init(&vlc, vlc_size, vlc_buf);
    ms_struct ms;
    ms_init(&ms, ms_size, ms_buf);

    const ui32 p = 30 - missing_msbs;

    //e_val: E values for a line (these are the highest set bit)
    //cx_val: is the context values
    //Each byte stores the info for the 2 sample. For E, it is maximum
    // of the two samples, while for cx, it is the OR of these two samples.
    //The maximum is between the pixel at the bottom left of one quad
    // and the bottom right of the earlier quad. The same is true for cx.
    //For a 1024 pixels, we need 512 bytes, the 2 extra,
    // one for the non-existing earlier quad, and one for beyond the
    // the end
    // The AVX2 right_shift and left_shift lane patterns are implemented by
    // v256_permute_right() and v256_permute_left().

    ui32 n_loop = (width + 15) / 16;

    v256 e_val_vec[65];
    for (ui32 i = 0; i < ojph_min(64, n_loop); ++i)
        e_val_vec[i] = v256_setzero_si256();

    v256 prev_e_val_vec = v256_setzero_si256();

    v256 cx_val_vec[65];
    v256 prev_cx_val_vec = v256_setzero_si256();

    ui32 prev_cq = 0;

    v256 tmp;

    /* 2 lines per iteration */
    for (ui32 y = 0; y < height; y += 2)
    {
        e_val_vec[n_loop] = prev_e_val_vec;
        /* lcxp[0] = (ui8)((rho[0] & 8) >> 3); */
        tmp = v256_and_si256(prev_cx_val_vec, v256_set1_epi32(8));
        cx_val_vec[n_loop] = v256_srli_epi32(tmp, 3);

        prev_e_val_vec = v256_setzero_si256();
        prev_cx_val_vec = v256_setzero_si256();

        ui32 *sp = buf + y * stride;

        if (y == 0)
            encode_x_loop<1>(sp, stride, height, y, n_loop, _width,
                             ignore, p, mel, vlc, ms,
                             e_val_vec, prev_e_val_vec,
                             cx_val_vec, prev_cx_val_vec, prev_cq);
        else
            encode_x_loop<2>(sp, stride, height, y, n_loop, _width,
                             ignore, p, mel, vlc, ms,
                             e_val_vec, prev_e_val_vec,
                             cx_val_vec, prev_cx_val_vec, prev_cq);

        tmp = v256_permute_right(cx_val_vec[0]);
        tmp = v256_slli_epi32(tmp, 2);
        tmp = v256_add_epi32(tmp, cx_val_vec[0]);
        prev_cq = (ui32)v256_cvtsi256_si32(tmp);
    }

    ms_terminate(&ms);
    vlc_drain(&vlc);
    terminate_mel_vlc(&mel, &vlc);

    //copy to elastic
    lengths[0] = mel.pos + vlc.pos + ms.pos;
    elastic->get_buffer(mel.pos + vlc.pos + ms.pos, coded);
    memcpy(coded->buf, ms.buf, ms.pos);
    memcpy(coded->buf + ms.pos, mel.buf, mel.pos);
    memcpy(coded->buf + ms.pos + mel.pos, vlc.buf - vlc.pos + 1, vlc.pos);

    // put in the interface locator word
    ui32 num_bytes = mel.pos + vlc.pos;
    coded->buf[lengths[0]-1] = (ui8)(num_bytes >> 4);
    coded->buf[lengths[0]-2] = coded->buf[lengths[0]-2] & 0xF0;
    coded->buf[lengths[0]-2] =
        (ui8)(coded->buf[lengths[0]-2] | (num_bytes & 0xF));

    coded->avail_size -= lengths[0];
}

} /* namespace local */
} /* namespace ojph */

