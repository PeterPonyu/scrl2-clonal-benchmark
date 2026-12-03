# vast.ai instance <INSTANCE_ID> (<LABEL>): <status: running | stopped at a cap | destroyed>

Template (benchmark/box/RENTAL.md): copy next to the results with RENTAL.json; rules, item 16. Ids, billing and driver
logs stay local (rules, item 18); a public deposit carries only a BOX.md with the hardware and software.

- **Offer and machine:** offer <OFFER_ID>, machine <MACHINE_ID>, host <HOST_ID>, label <LABEL>; datacenter <yes/no>,
  <LOCATION>; verified <yes/no>; reliability <R>; download <Mb/s>; bandwidth <$/GB down>, <$/GB up>.
- **Hardware:** <CPU model>, <effective cores> (visible threads <n>, cgroup quota <q>, <threads per core>, AVX-512
  <yes/no>), <RAM> GB RAM, <DISK> GB disk; GPU <none | model, VRAM, driver, CUDA> (not used).
- **Image:** `ubuntu:noble-20261024.1` (index digest sha256:fe81560990fa…, amd64 sha256:78d4744ead1f…); tag checked
  <UTC> with the rules' curl: HTTP <200>; the SSH onstart of item 7 set at create.
- **Code:** commit `<SHA>`; capsule `<capsule-….tar.gz>`, <kB>, sha256 `<…>`.
- **Price and caps:** quoted $<…>/h (API dph_total $<…>/h); caps $<…> and <…> h, credit floor $1; laptop watchdog
  (systemd-inhibit: <lock listed / not listed>) and the box guard; both stop, neither destroys.
- **Auto-destroy:** <approved by the user's yes to "rent, auto-destroy" (<words>) | not approved>.
- **Slots:** <N> light runs side by side (BENCH_SLOTS <S>, 8 cores each); heavy runs alone.
- **Times (UTC):** created <…>, running <…>, ssh <…>, capsule up <…>, setup done <…>, cross-check passed <…>, job
  start <…>, finished <…>, stopped <…>, destroyed <…>.
- **Cost:** <billed hours> h, own cost $<…> (<charge lines | instance record>); credit $<before> before, $<after> after
  (shared account).
- **Checks:** cross-check <PASS…; time ratio median …>; return manifest <n> files, <MB>, every sha256 matched;
  completeness <planned / finished / with cause / missing 0>.
- **Files beside this one:** machine.json, lscpu.txt, out/machine.txt, out/setup/<env>.pip-freeze.txt, out/setup.log,
  out/pipeline.out and the job's logs (driver.log), watchdog.log, finish.log, spend.json.
- **Incidents:** <none | each with its UTC time, what happened, what was done, and its cost>.
