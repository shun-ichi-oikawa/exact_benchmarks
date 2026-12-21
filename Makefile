CC      = gcc
CFLAGS  = -O2 -Wall
LDFLAGS = -lm

TARGETS = 01_rigid_pendulum/pendulum_exact \
          02_grad_b_drift/grad_b_exact \
          03_tokamak_rz/tokamak_rz_exact \
          04_bessel_pitch/bessel_pitch_exact

all: $(TARGETS)

%: %.c
	$(CC) $(CFLAGS) $< -o $@ $(LDFLAGS)

clean:
	rm -f $(TARGETS) *.dat */*.dat
