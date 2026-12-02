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
    // SIMD kernels
    /////////////////////////////////////////////////////////////////////////
    // Each iteration processes 8 columns of 2 lines, that is 4 quads; lane
    // i of a v128_t holds the data of quad i.  Within a quad, samples are
    // numbered 0 (top-left), 1 (bottom-left), 2 (top-right) and
    // 3 (bottom-right).

    //////////////////////////////////////////////////////////////////////////
    // count of leading zeros of each 32-bit lane, 32 for 0; the integer is
    // converted to float and the exponent read back
    static inline v128_t lzcnt_u32x4(v128_t v)
    {
      // keep the 8 MSBs so the conversion cannot round up
      v = wasm_v128_andnot(v, wasm_u32x4_shr(v, 8));
      v = wasm_f32x4_convert_i32x4(v);
      v = wasm_u32x4_shr(v, 23);                           // exponent
      v = wasm_u16x8_sub_sat(wasm_i32x4_splat(158), v);    // undo bias
      v = wasm_i16x8_min(v, wasm_i32x4_splat(32));         // clamp at 32
      return v;
    }

    //////////////////////////////////////////////////////////////////////////
    // (1 << n) for each lane, n in [0, 31]; 2^n is formed as a float and
    // converted to an unsigned integer
    static inline v128_t pow2_u32x4(v128_t n)
    {
      v128_t f = wasm_i32x4_shl(wasm_i32x4_add(n, wasm_i32x4_splat(127)), 23);
      return wasm_u32x4_trunc_sat_f32x4(f);
    }

    //////////////////////////////////////////////////////////////////////////
    // e_q, s (v_n) for the 4 samples of each quad, rho and e_qmax.
    // src[0], src[1] hold the 8 samples of the upper line, src[2], src[3]
    // those of the lower line.
    static inline void
    proc_pixel(const v128_t *src, ui32 p, v128_t *eq_vec, v128_t *s_vec,
               v128_t &rho_vec, v128_t &e_qmax_vec)
    {
      v128_t t[4];
      t[0] = wasm_i32x4_shuffle(src[0], src[1], 0, 2, 4, 6);
      t[1] = wasm_i32x4_shuffle(src[2], src[3], 0, 2, 4, 6);
      t[2] = wasm_i32x4_shuffle(src[0], src[1], 1, 3, 5, 7);
      t[3] = wasm_i32x4_shuffle(src[2], src[3], 1, 3, 5, 7);

      const v128_t zero = wasm_i32x4_splat(0);
      const v128_t one = wasm_i32x4_splat(1);
      v128_t rho[4];
      for (int i = 0; i < 4; ++i)
      {
        v128_t val = wasm_i32x4_add(t[i], t[i]);  // multiply by 2, drop sign
        val = wasm_u32x4_shr(val, p);             // 2 \mu_p + x
        val = wasm_v128_and(val, wasm_i32x4_splat((int)~1u)); // 2 \mu_p
        v128_t nz = wasm_v128_not(wasm_i32x4_eq(val, zero));  // val != 0

        // e_q = 32 - count_leading_zeros(--val); // 2\mu_p - 1
        val = wasm_i32x4_sub(val, one);
        v128_t eq = wasm_i32x4_sub(wasm_i32x4_splat(32), lzcnt_u32x4(val));

        // s = --val + (t >> 31); // v_n = 2(\mu_p-1) + s_n
        val = wasm_i32x4_sub(val, one);
        v128_t s = wasm_i32x4_add(wasm_u32x4_shr(t[i], 31), val);

        eq_vec[i] = wasm_v128_and(eq, nz);
        s_vec[i] = wasm_v128_and(s, nz);
        rho[i] = wasm_u32x4_shr(nz, 31);
      }

      e_qmax_vec = wasm_i32x4_max(wasm_i32x4_max(eq_vec[0], eq_vec[1]),
                                  wasm_i32x4_max(eq_vec[2], eq_vec[3]));
      rho_vec = wasm_v128_or(
        wasm_v128_or(rho[0], wasm_i32x4_shl(rho[1], 1)),
        wasm_v128_or(wasm_i32x4_shl(rho[2], 2), wasm_i32x4_shl(rho[3], 3)));
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    proc_ms_encode(ms_struct *msp, v128_t tuple_vec, v128_t uq_vec,
                   v128_t rho_vec, const v128_t *s_vec)
    {
      const v128_t zero = wasm_i32x4_splat(0);
      if (wasm_i32x4_bitmask(wasm_i32x4_eq(rho_vec, zero)) == 0xF)
        return; // no significant sample, nothing to code

      // m = (rho[i] & (1 << j)) ? Uq[i] - ((tuple[i] >> j) & 1) : 0;
      // cwd = s & ((1U << m) - 1)
      // Uq <= 31, so m is in [0, 31]
      v128_t m_vec[4], cwd_vec[4];
      for (int j = 0; j < 4; ++j)
      {
        const v128_t bit = wasm_i32x4_splat(1 << j);
        v128_t t = wasm_u32x4_shr(wasm_v128_and(tuple_vec, bit), (ui32)j);
        t = wasm_i32x4_sub(uq_vec, t);
        v128_t sig = wasm_v128_not(
          wasm_i32x4_eq(wasm_v128_and(rho_vec, bit), zero));
        m_vec[j] = wasm_v128_and(sig, t);
        v128_t mask =
          wasm_i32x4_sub(pow2_u32x4(m_vec[j]), wasm_i32x4_splat(1));
        cwd_vec[j] = wasm_v128_and(mask, s_vec[j]);
      }

      // pairs of samples are joined in 64-bit lanes:
      // cwd01 = cwd0 + cwd1 * 2^m0 (same as cwd0 | cwd1 << m0)
      v128_t p0 = pow2_u32x4(m_vec[0]), p2 = pow2_u32x4(m_vec[2]);
      v128_t c01[2], c23[2];
      c01[0] = wasm_i64x2_add(wasm_u64x2_extend_low_u32x4(cwd_vec[0]),
        wasm_i64x2_mul(wasm_u64x2_extend_low_u32x4(cwd_vec[1]),
                       wasm_u64x2_extend_low_u32x4(p0)));
      c01[1] = wasm_i64x2_add(wasm_u64x2_extend_high_u32x4(cwd_vec[0]),
        wasm_i64x2_mul(wasm_u64x2_extend_high_u32x4(cwd_vec[1]),
                       wasm_u64x2_extend_high_u32x4(p0)));
      c23[0] = wasm_i64x2_add(wasm_u64x2_extend_low_u32x4(cwd_vec[2]),
        wasm_i64x2_mul(wasm_u64x2_extend_low_u32x4(cwd_vec[3]),
                       wasm_u64x2_extend_low_u32x4(p2)));
      c23[1] = wasm_i64x2_add(wasm_u64x2_extend_high_u32x4(cwd_vec[2]),
        wasm_i64x2_mul(wasm_u64x2_extend_high_u32x4(cwd_vec[3]),
                       wasm_u64x2_extend_high_u32x4(p2)));
      v128_t l01 = wasm_i32x4_add(m_vec[0], m_vec[1]);
      v128_t l23 = wasm_i32x4_add(m_vec[2], m_vec[3]);

      ui64 cwd01[4], cwd23[4];
      int len01[4], len23[4];
      wasm_v128_store(cwd01, c01[0]); wasm_v128_store(cwd01 + 2, c01[1]);
      wasm_v128_store(cwd23, c23[0]); wasm_v128_store(cwd23 + 2, c23[1]);
      wasm_v128_store(len01, l01);
      wasm_v128_store(len23, l23);

      for (int i = 0; i < 4; ++i)
      {
        if (len01[i] + len23[i] <= 64) {
          if (len01[i] + len23[i] > 0)
            ms_encode_nodefer(msp, cwd01[i] | (cwd23[i] << len01[i]),
                              len01[i] + len23[i]);
        }
        else {
          ms_encode_nodefer(msp, cwd01[i], len01[i]);
          ms_encode_nodefer(msp, cwd23[i], len23[i]);
        }
      }
      ms_drain(msp);
    }

    //////////////////////////////////////////////////////////////////////////
    static inline v128_t
    cal_eps_vec(const v128_t *eq_vec, v128_t u_q_vec, v128_t e_qmax_vec)
    {
      // if (u_q[i] > 0) eps[i] |= (e_q[i * 4 + j] == e_qmax[i]) << j;
      v128_t eps = wasm_u32x4_shr(wasm_i32x4_eq(eq_vec[0], e_qmax_vec), 31);
      for (int j = 1; j < 4; ++j)
      {
        v128_t t = wasm_u32x4_shr(wasm_i32x4_eq(eq_vec[j], e_qmax_vec), 31);
        eps = wasm_v128_or(eps, wasm_i32x4_shl(t, (ui32)j));
      }
      v128_t u_q_mask = wasm_i32x4_gt(u_q_vec, wasm_i32x4_splat(0));
      return wasm_v128_and(u_q_mask, eps);
    }

    //////////////////////////////////////////////////////////////////////////
    // MEL for the first line pair
    static inline void
    proc_mel_encode1(mel_struct *melp, v128_t cq_vec, v128_t rho_vec,
                     v128_t u_q_vec, ui32 i_max)
    {
      const v128_t zero = wasm_i32x4_splat(0);
      // if (c_q[i] == 0) mel_encode(&mel, rho[i] != 0);
      ui32 need = (ui32)wasm_i32x4_bitmask(wasm_i32x4_eq(cq_vec, zero));
      ui32 bit = ~(ui32)wasm_i32x4_bitmask(wasm_i32x4_eq(rho_vec, zero));
      // if (u_q[i] > 0 && u_q[i + 1] > 0)
      //   mel_encode(&mel, ojph_min(u_q[i], u_q[i + 1]) > 2);
      v128_t u_q1 = wasm_i32x4_shuffle(u_q_vec, u_q_vec, 1, 0, 3, 2);
      ui32 need2 = (ui32)wasm_i32x4_bitmask(
        wasm_v128_and(wasm_i32x4_gt(u_q_vec, zero),
                      wasm_i32x4_gt(u_q1, zero)));
      ui32 bit2 = (ui32)wasm_i32x4_bitmask(
        wasm_i32x4_gt(wasm_i32x4_min(u_q_vec, u_q1), wasm_i32x4_splat(2)));

      for (ui32 i = 0; i < i_max; i += 2)
      {
        if ((need >> i) & 1)
          mel_encode(melp, (bit >> i) & 1);
        if (i + 1 < i_max && ((need >> (i + 1)) & 1))
          mel_encode(melp, (bit >> (i + 1)) & 1);
        if ((need2 >> i) & 1)
          mel_encode(melp, (bit2 >> i) & 1);
      }
    }

    //////////////////////////////////////////////////////////////////////////
    // MEL for the remaining line pairs
    static inline void
    proc_mel_encode2(mel_struct *melp, v128_t cq_vec, v128_t rho_vec,
                     ui32 i_max)
    {
      const v128_t zero = wasm_i32x4_splat(0);
      ui32 need = (ui32)wasm_i32x4_bitmask(wasm_i32x4_eq(cq_vec, zero));
      need &= (1u << i_max) - 1;
      if (need == 0)
        return;
      ui32 bit = ~(ui32)wasm_i32x4_bitmask(wasm_i32x4_eq(rho_vec, zero));
      while (need) {
        ui32 i = (ui32)count_trailing_zeros(need);
        mel_encode(melp, (bit >> i) & 1);
        need &= need - 1;
      }
    }

    //////////////////////////////////////////////////////////////////////////
    static inline void
    build_vlc_uvlc_pair(const ui32 *tuple, const ui32 *u_q, ui32 i,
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

    //////////////////////////////////////////////////////////////////////////
    static inline void
    proc_vlc_encode(vlc_struct *vlcp, const ui32 *tuple, const ui32 *u_q,
                    ui32 i_max, const ui32 *uvlc_tbl)
    {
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

    //////////////////////////////////////////////////////////////////////////
    template<int PASS>
    static inline void
    encode_x_loop(ui32 *sp, ui32 stride, ui32 height, ui32 y, ui32 n_loop,
                  ui32 _width, ui32 ignore, ui32 p,
                  mel_struct &mel, vlc_struct &vlc, ms_struct &ms,
                  v128_t *e_val_vec, v128_t &prev_e_val_vec,
                  v128_t *cx_val_vec, v128_t &prev_cx_val_vec,
                  ui32 &prev_cq)
    {
      const ui32 *vlc_tbl = (PASS == 1) ? vlc_tbl0 : vlc_tbl1;
      const ui32 *uvlc_tbl = (PASS == 1) ? uvlc_tbl_pair1 : uvlc_tbl_pair2;
      const v128_t zero = wasm_i32x4_splat(0);
      const v128_t one = wasm_i32x4_splat(1);

      for (ui32 x = 0; x < n_loop; ++x)
      {
        // t = sp[i];
        v128_t src_vec[4];
        if ((x == (n_loop - 1)) && (_width % 8)) {
          ui32 tmp_buf[8] = { 0 };
          memcpy(tmp_buf, sp, (_width % 8) * sizeof(ui32));
          src_vec[0] = wasm_v128_load(tmp_buf);
          src_vec[1] = wasm_v128_load(tmp_buf + 4);
          if (y + 1 < height) {
            memcpy(tmp_buf, sp + stride, (_width % 8) * sizeof(ui32));
            src_vec[2] = wasm_v128_load(tmp_buf);
            src_vec[3] = wasm_v128_load(tmp_buf + 4);
          }
          else
            src_vec[2] = src_vec[3] = zero;
        }
        else {
          src_vec[0] = wasm_v128_load(sp);
          src_vec[1] = wasm_v128_load(sp + 4);
          if (y + 1 < height) {
            src_vec[2] = wasm_v128_load(sp + stride);
            src_vec[3] = wasm_v128_load(sp + stride + 4);
          }
          else
            src_vec[2] = src_vec[3] = zero;
          sp += 8;
        }

        v128_t eq_vec[4], s_vec[4], rho_vec, e_qmax_vec;
        proc_pixel(src_vec, p, eq_vec, s_vec, rho_vec, e_qmax_vec);

        // max_e[i] = ojph_max(lep[i + 1], lep[i + 2]) - 1;
        v128_t t = wasm_i32x4_shuffle(e_val_vec[x], e_val_vec[x + 1],
                                      1, 2, 3, 4);
        v128_t max_e_vec =
          wasm_i32x4_sub(wasm_i32x4_max(t, e_val_vec[x]), one);

        // kappa[i] = (rho[i] & (rho[i] - 1)) ? ojph_max(1, max_e[i]) : 1;
        v128_t cmp = wasm_i32x4_eq(
          wasm_v128_and(rho_vec, wasm_i32x4_sub(rho_vec, one)), zero);
        v128_t kappa_vec = wasm_i32x4_max(wasm_v128_and(cmp, one),
          wasm_v128_andnot(wasm_i32x4_max(max_e_vec, one), cmp));

        // c_q for the next quad
        if (PASS == 1) {
          // c_q[i + 1] = (rho[i] >> 1) | (rho[i] & 1);
          t = wasm_v128_or(wasm_u32x4_shr(rho_vec, 1),
                           wasm_v128_and(rho_vec, one));
        }
        else {
          // c_q[i + 1] = (lcxp[i + 1] + (lcxp[i + 2] << 2))
          //            | (((rho[i] & 4) >> 1) | ((rho[i] & 8) >> 2));
          v128_t lcxp1 = wasm_i32x4_shuffle(cx_val_vec[x], cx_val_vec[x + 1],
                                            1, 2, 3, 4);
          v128_t lcxp2 = wasm_i32x4_shuffle(cx_val_vec[x], cx_val_vec[x + 1],
                                            2, 3, 4, 5);
          t = wasm_i32x4_add(lcxp1, wasm_i32x4_shl(lcxp2, 2));
          t = wasm_v128_or(t, wasm_u32x4_shr(
            wasm_v128_and(rho_vec, wasm_i32x4_splat(4)), 1));
          t = wasm_v128_or(t, wasm_u32x4_shr(
            wasm_v128_and(rho_vec, wasm_i32x4_splat(8)), 2));
        }
        v128_t cq_vec = wasm_i32x4_replace_lane(
          wasm_i32x4_shuffle(t, t, 0, 0, 1, 2), 0, (int)prev_cq);
        prev_cq = (ui32)wasm_i32x4_extract_lane(t, 3);

        // lep[0] = ojph_max(lep[0], (ui8)e_q[1]); lep++;
        // lep[0] = (ui8)e_q[3];
        t = wasm_i32x4_shuffle(prev_e_val_vec, eq_vec[3], 0, 4, 5, 6);
        prev_e_val_vec = wasm_i32x4_shuffle(eq_vec[3], zero, 3, 4, 4, 4);
        e_val_vec[x] = wasm_i32x4_max(eq_vec[1], t);

        // lcxp[0] = (ui8)(lcxp[0] | (ui8)((rho[0] & 2) >> 1)); lcxp++;
        // lcxp[0] = (ui8)((rho[0] & 8) >> 3);
        t = wasm_i32x4_shuffle(prev_cx_val_vec, rho_vec, 0, 4, 5, 6);
        prev_cx_val_vec = wasm_i32x4_shuffle(rho_vec, zero, 3, 4, 4, 4);
        t = wasm_u32x4_shr(wasm_v128_and(t, wasm_i32x4_splat(8)), 3);
        cx_val_vec[x] = wasm_v128_or(t,
          wasm_u32x4_shr(wasm_v128_and(rho_vec, wasm_i32x4_splat(2)), 1));

        // Uq[i] = ojph_max(e_qmax[i], kappa[i]); u_q[i] = Uq[i] - kappa[i];
        v128_t uq_vec = wasm_i32x4_max(kappa_vec, e_qmax_vec);
        v128_t u_q_vec = wasm_i32x4_sub(uq_vec, kappa_vec);

        // tuple[i] = vlc_tbl[(c_q[i] << 8) + (rho[i] << 4) + eps[i]];
        v128_t eps_vec = cal_eps_vec(eq_vec, u_q_vec, e_qmax_vec);
        v128_t idx = wasm_i32x4_add(
          wasm_i32x4_add(wasm_i32x4_shl(cq_vec, 8), wasm_i32x4_shl(rho_vec, 4)),
          eps_vec);
        ui32 tuple[6], u_q[6];
        tuple[0] = vlc_tbl[wasm_u32x4_extract_lane(idx, 0)];
        tuple[1] = vlc_tbl[wasm_u32x4_extract_lane(idx, 1)];
        tuple[2] = vlc_tbl[wasm_u32x4_extract_lane(idx, 2)];
        tuple[3] = vlc_tbl[wasm_u32x4_extract_lane(idx, 3)];
        v128_t tuple_vec = wasm_v128_load(tuple);

        ui32 _ignore = ((n_loop - 1) == x) ? ignore : 0;
        ui32 i_max = 4 - (_ignore / 2);

        if (PASS == 1)
          proc_mel_encode1(&mel, cq_vec, rho_vec, u_q_vec, i_max);
        else
          proc_mel_encode2(&mel, cq_vec, rho_vec, i_max);

        proc_ms_encode(&ms, tuple_vec, uq_vec, rho_vec, s_vec);

        wasm_v128_store(tuple, wasm_u32x4_shr(tuple_vec, 4));
        wasm_v128_store(u_q, u_q_vec);
        if (i_max & 1) { tuple[i_max] = 0; u_q[i_max] = 0; }
        tuple[4] = 0; u_q[4] = 0;
        proc_vlc_encode(&vlc, tuple, u_q, i_max, uvlc_tbl);
      }
    }

    //////////////////////////////////////////////////////////////////////////
    void ojph_encode_codeblock_wasm(ui32* buf, ui32 missing_msbs,
                                    ui32 num_passes, ui32 _width, ui32 height,
                                    ui32 stride, ui32* lengths,
                                    ojph::mem_elastic_allocator *elastic,
                                    ojph::coded_lists *& coded)
    {
      ojph_unused(num_passes);                      //currently not used

      ui32 width = (_width + 7) & ~7u;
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
      //Each lane stores the info for one quad.  For E, it is the maximum
      // of two samples, while for cx, it is the OR of these two samples.
      //The maximum is between the pixel at the bottom left of one quad
      // and the bottom right of the earlier quad. The same is true for cx.
      //A code-block line of 1024 samples has 512 quads, which take 128
      // vectors; one more vector holds the entry beyond the end.
      const ui32 n_loop = width / 8;

      v128_t e_val_vec[129];
      for (ui32 i = 0; i < n_loop; ++i)
        e_val_vec[i] = wasm_i32x4_splat(0);
      v128_t prev_e_val_vec = wasm_i32x4_splat(0);

      v128_t cx_val_vec[129];
      v128_t prev_cx_val_vec = wasm_i32x4_splat(0);

      ui32 prev_cq = 0;

      // 2 lines per iteration
      for (ui32 y = 0; y < height; y += 2)
      {
        e_val_vec[n_loop] = prev_e_val_vec;
        // lcxp[0] = (ui8)((rho[0] & 8) >> 3);
        cx_val_vec[n_loop] = wasm_u32x4_shr(
          wasm_v128_and(prev_cx_val_vec, wasm_i32x4_splat(8)), 3);

        prev_e_val_vec = wasm_i32x4_splat(0);
        prev_cx_val_vec = wasm_i32x4_splat(0);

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

        // c_q[0] for the next line pair = lcxp[0] + (lcxp[1] << 2)
        prev_cq = (ui32)wasm_i32x4_extract_lane(cx_val_vec[0], 0)
          + ((ui32)wasm_i32x4_extract_lane(cx_val_vec[0], 1) << 2);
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

  } // !local
} // !ojph
