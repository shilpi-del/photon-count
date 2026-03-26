/*
 * burst_counter.c — Single-molecule Cy5 fluorescence burst detection firmware
 * Target: STM32L476RG, 80 MHz SYSCLK, SiPM MicroFJ-30035 + ADCMP600
 * PA0/EXTI0 rising-edge photon pulses, TIM2 free-running 80 MHz 32-bit timestamp
 *
 * Burst detection: inter-photon time (IPT) state machine, NOT fixed binning.
 * Ring buffer decouples ISR from main-loop processing.
 */

#include "stm32l4xx.h"
#include <stdint.h>
#include <string.h>
#include <stdio.h>

/* ── Timing (80 MHz timer tick = 12.5 ns) ──────────────────────────────── */
#define TICKS_PER_US       80U
#define DEFAULT_TMAX       (200U  * TICKS_PER_US)  /* 200 µs inter-photon max  */
#define DEFAULT_TGAP       (500U  * TICKS_PER_US)  /* 500 µs silence → end     */
#define DEFAULT_NMIN       8U                       /* min photons per burst    */
#define DEAD_TICKS         40U                      /* 500 ns retrigger guard   */
#define ACQ_SHORT_MS       60000U                   /* 60 s  calibration run    */
#define ACQ_ASSAY_MS       300000U                  /* 300 s clinical assay     */

/* ── Ring buffer (4 KB in 128 KB SRAM) ─────────────────────────────────── */
#define RING_SIZE          1024U
#define RING_MASK          (RING_SIZE - 1U)

static volatile uint32_t ring[RING_SIZE];
static volatile uint32_t r_head;                    /* written by ISR only      */
static volatile uint32_t r_tail;                    /* read by main loop only   */
static volatile uint32_t overflow_cnt;
static volatile uint32_t last_isr_ts;               /* dead-time comparison     */

/* ── Burst state machine ───────────────────────────────────────────────── */
typedef enum { ST_IDLE, ST_BURST } state_t;
static state_t    bst_state;
static uint32_t   bst_start;                        /* TIM2 tick of first photon */
static uint32_t   bst_count;                        /* photons in current burst  */
static uint32_t   bst_last_ts;                      /* last photon timestamp     */
static uint32_t   total_bursts;

/* ── Configurable thresholds (UART-settable) ───────────────────────────── */
static uint32_t cfg_tmax = DEFAULT_TMAX;
static uint32_t cfg_tgap = DEFAULT_TGAP;
static uint32_t cfg_nmin = DEFAULT_NMIN;

/* ── Acquisition control ───────────────────────────────────────────────── */
typedef enum { MODE_SUMMARY, MODE_STREAM } outmode_t;
static outmode_t  out_mode = MODE_SUMMARY;
static uint32_t   acq_dur_ms = ACQ_ASSAY_MS;
static volatile uint8_t acq_run;
static uint32_t   acq_start_tick;

/* ── Calibration table (flash, 8 points: pM → bursts/min) ─────────────── */
typedef struct { float conc_pM; float rate_bpm; } cal_pt_t;
static const cal_pt_t cal_table[8] = {
    {    1.0f,    0.5f }, {    3.0f,    1.5f },
    {   10.0f,    5.0f }, {   30.0f,   15.0f },
    {  100.0f,   45.0f }, {  300.0f,  120.0f },
    { 1000.0f,  350.0f }, {10000.0f, 2000.0f }
};

/* ── UART TX (USART2, 115200 baud) ─────────────────────────────────────── */
static char tx_buf[128];

static void uart_puts(const char *s) {
    while (*s) {
        while (!(USART2->ISR & USART_ISR_TXE)) {}
        USART2->TDR = (uint8_t)*s++;
    }
}

static uint8_t uart_rx_ready(void) {
    return (USART2->ISR & USART_ISR_RXNE) ? 1U : 0U;
}

static char uart_getc(void) { return (char)(USART2->RDR & 0xFF); }

/* ══════════════════════════════════════════════════════════════════════════
 *  ISR — Photon arrival on PA0 / EXTI0
 *  Budget: <80 cycles. No FP, no branching beyond dead-time check.
 * ══════════════════════════════════════════════════════════════════════════ */
void EXTI0_IRQHandler(void) {
    EXTI->PR1 = EXTI_PR1_PIF0;                     /* clear pending flag       */
    uint32_t ts = TIM2->CNT;
    if ((ts - last_isr_ts) < DEAD_TICKS) return;   /* dead-time reject         */
    last_isr_ts = ts;

    uint32_t nxt = (r_head + 1U) & RING_MASK;
    if (nxt == r_tail) { overflow_cnt++; return; }  /* buffer full              */
    ring[r_head] = ts;
    r_head = nxt;                                   /* publish to main loop     */
}

/* ── Ring buffer drain (called from main loop) ─────────────────────────── */
static inline int ring_get(uint32_t *ts) {
    if (r_tail == r_head) return 0;
    *ts = ring[r_tail];
    r_tail = (r_tail + 1U) & RING_MASK;
    return 1;
}

/* ══════════════════════════════════════════════════════════════════════════
 *  Burst detection — IPT state machine (main-loop context)
 * ══════════════════════════════════════════════════════════════════════════ */
static void burst_validate(void) {
    if (bst_count >= cfg_nmin) {
        total_bursts++;
        if (out_mode == MODE_STREAM) {
            uint32_t dur_us = (bst_last_ts - bst_start) / TICKS_PER_US;
            uint32_t ts_ms  = bst_start / (TICKS_PER_US * 1000U);
            snprintf(tx_buf, sizeof(tx_buf),
                     "BURST,%lu,%lu,%lu\r\n",
                     (unsigned long)ts_ms,
                     (unsigned long)bst_count,
                     (unsigned long)dur_us);
            uart_puts(tx_buf);
        }
    }
    bst_state = ST_IDLE;
    bst_count = 0;
}

static void burst_process(uint32_t ts) {
    uint32_t dt = ts - bst_last_ts;                 /* wraps correctly (uint32) */
    switch (bst_state) {
    case ST_IDLE:
        bst_state  = ST_BURST;
        bst_start  = ts;
        bst_count  = 1;
        break;
    case ST_BURST:
        if (dt <= cfg_tmax) {
            bst_count++;                            /* photon belongs to burst  */
        } else {
            burst_validate();                       /* finalize previous burst  */
            bst_state = ST_BURST;                   /* start new with this photon */
            bst_start = ts;
            bst_count = 1;
        }
        break;
    }
    bst_last_ts = ts;
}

/* Gap timeout check (called every main-loop iteration) */
static void burst_check_gap(void) {
    if (bst_state == ST_BURST) {
        uint32_t elapsed = TIM2->CNT - bst_last_ts;
        if (elapsed >= cfg_tgap)
            burst_validate();
    }
}

/* ══════════════════════════════════════════════════════════════════════════
 *  Concentration estimation — log-log linear interpolation
 * ══════════════════════════════════════════════════════════════════════════ */
static float log2f_fast(float x) {                  /* good enough for LUT interp */
    union { float f; uint32_t u; } v = { .f = x };
    float y = (float)(int32_t)(v.u >> 23) - 127.0f;
    v.u = (v.u & 0x007FFFFFU) | 0x3F800000U;
    y += v.f - 1.0f;                               /* linear approx mantissa   */
    return y;
}

static float estimate_conc_pM(float bursts_per_min) {
    if (bursts_per_min <= cal_table[0].rate_bpm) return cal_table[0].conc_pM;
    for (int i = 0; i < 7; i++) {
        if (bursts_per_min <= cal_table[i + 1].rate_bpm) {
            float log_r0 = log2f_fast(cal_table[i].rate_bpm);
            float log_r1 = log2f_fast(cal_table[i + 1].rate_bpm);
            float log_c0 = log2f_fast(cal_table[i].conc_pM);
            float log_c1 = log2f_fast(cal_table[i + 1].conc_pM);
            float t = (log2f_fast(bursts_per_min) - log_r0) / (log_r1 - log_r0);
            float log_c = log_c0 + t * (log_c1 - log_c0);
            /* 2^log_c via bit manipulation */
            union { float f; uint32_t u; } r;
            int32_t e = (int32_t)log_c;
            float frac = log_c - (float)e;
            r.u = ((uint32_t)(e + 127) << 23) | (uint32_t)(frac * 8388608.0f);
            return r.f;
        }
    }
    return cal_table[7].conc_pM;                    /* above range              */
}

/* ── Emit summary at end of acquisition ────────────────────────────────── */
static void emit_summary(void) {
    float elapsed_min = (float)acq_dur_ms / 60000.0f;
    float bpm = (float)total_bursts / elapsed_min;
    float conc = estimate_conc_pM(bpm);
    snprintf(tx_buf, sizeof(tx_buf),
             "RESULT,%.2f,%.2f,%lu,%lu,%lu\r\n",
             (double)bpm, (double)conc,
             (unsigned long)(acq_dur_ms / 1000U),
             (unsigned long)total_bursts,
             (unsigned long)overflow_cnt);
    uart_puts(tx_buf);
}

/* ── Minimal UART command parser ───────────────────────────────────────── */
static char cmd_buf[64];
static uint8_t cmd_len;

static void parse_cmd(void) {
    cmd_buf[cmd_len] = '\0';
    if (strcmp(cmd_buf, "START") == 0) {
        acq_run = 1; total_bursts = 0; overflow_cnt = 0;
        bst_state = ST_IDLE; bst_count = 0;
        r_head = r_tail = 0;
        acq_start_tick = TIM2->CNT;
        uart_puts("OK START\r\n");
    } else if (strcmp(cmd_buf, "STOP") == 0) {
        acq_run = 0; emit_summary();
    } else if (strcmp(cmd_buf, "MODE STREAM") == 0) {
        out_mode = MODE_STREAM; uart_puts("OK STREAM\r\n");
    } else if (strcmp(cmd_buf, "MODE SUMMARY") == 0) {
        out_mode = MODE_SUMMARY; uart_puts("OK SUMMARY\r\n");
    } else if (strncmp(cmd_buf, "SET TMAX ", 9) == 0) {
        uint32_t v = 0; for (int i = 9; cmd_buf[i] >= '0' && cmd_buf[i] <= '9'; i++)
            v = v * 10 + (uint32_t)(cmd_buf[i] - '0');
        cfg_tmax = v * TICKS_PER_US; uart_puts("OK\r\n");
    } else if (strncmp(cmd_buf, "SET TGAP ", 9) == 0) {
        uint32_t v = 0; for (int i = 9; cmd_buf[i] >= '0' && cmd_buf[i] <= '9'; i++)
            v = v * 10 + (uint32_t)(cmd_buf[i] - '0');
        cfg_tgap = v * TICKS_PER_US; uart_puts("OK\r\n");
    } else if (strncmp(cmd_buf, "SET NMIN ", 9) == 0) {
        uint32_t v = 0; for (int i = 9; cmd_buf[i] >= '0' && cmd_buf[i] <= '9'; i++)
            v = v * 10 + (uint32_t)(cmd_buf[i] - '0');
        cfg_nmin = v; uart_puts("OK\r\n");
    } else if (strcmp(cmd_buf, "RESET") == 0) {
        acq_run = 0; bst_state = ST_IDLE; total_bursts = 0;
        overflow_cnt = 0; r_head = r_tail = 0;
        uart_puts("OK RESET\r\n");
    }
    cmd_len = 0;
}

static void uart_poll(void) {
    while (uart_rx_ready()) {
        char c = uart_getc();
        if (c == '\r' || c == '\n') { if (cmd_len > 0) parse_cmd(); }
        else if (cmd_len < sizeof(cmd_buf) - 1) cmd_buf[cmd_len++] = c;
    }
}

/* ══════════════════════════════════════════════════════════════════════════
 *  Peripheral init: TIM2, EXTI0/PA0, USART2
 * ══════════════════════════════════════════════════════════════════════════ */
static void hw_init(void) {
    /* ── Clocks ── */
    RCC->AHB2ENR  |= RCC_AHB2ENR_GPIOAEN;
    RCC->APB1ENR1 |= RCC_APB1ENR1_TIM2EN | RCC_APB1ENR1_USART2EN;

    /* ── TIM2: 32-bit free-run at 80 MHz (prescaler=0) ── */
    TIM2->PSC  = 0;
    TIM2->ARR  = 0xFFFFFFFFU;
    TIM2->CR1  = TIM_CR1_CEN;

    /* ── PA0: input, EXTI0 rising edge ── */
    GPIOA->MODER &= ~GPIO_MODER_MODE0_Msk;         /* input mode               */
    SYSCFG->EXTICR[0] = (SYSCFG->EXTICR[0] & ~0xFU) | 0x0U;  /* PA0 → EXTI0  */
    EXTI->IMR1  |= EXTI_IMR1_IM0;
    EXTI->RTSR1 |= EXTI_RTSR1_RT0;
    NVIC_SetPriority(EXTI0_IRQn, 0);                /* highest priority         */
    NVIC_EnableIRQ(EXTI0_IRQn);

    /* ── USART2 on PA2(TX)/PA3(RX), 115200 8N1 ── */
    GPIOA->MODER  = (GPIOA->MODER & ~(0xFU << 4)) | (0xAU << 4); /* AF mode   */
    GPIOA->AFR[0] = (GPIOA->AFR[0] & ~0xFF00U) | 0x7700U;        /* AF7       */
    USART2->BRR   = 80000000U / 115200U;            /* ~694                     */
    USART2->CR1   = USART_CR1_TE | USART_CR1_RE | USART_CR1_UE;
}

/* ══════════════════════════════════════════════════════════════════════════
 *  Main loop
 * ══════════════════════════════════════════════════════════════════════════ */
int main(void) {
    hw_init();
    uart_puts("RDY\r\n");

    for (;;) {
        uart_poll();

        if (!acq_run) continue;

        /* Drain ring buffer → burst state machine */
        uint32_t ts;
        while (ring_get(&ts))
            burst_process(ts);

        burst_check_gap();

        /* Check acquisition timeout */
        uint32_t elapsed = (TIM2->CNT - acq_start_tick) / TICKS_PER_US;
        if (elapsed / 1000U >= acq_dur_ms) {
            if (bst_state == ST_BURST) burst_validate();
            acq_run = 0;
            emit_summary();
        }
    }
}
