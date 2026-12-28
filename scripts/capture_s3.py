#!/usr/bin/env python3
"""Read <<<NOVSA_JSON_BEGIN>>> ... <<<NOVSA_JSON_END>>> from USB serial."""
import sys
import time
import serial

def main():
    port = sys.argv[1] if len(sys.argv) > 1 else "/dev/ttyACM0"
    out_path = sys.argv[2] if len(sys.argv) > 2 else "/tmp/s3_novsa_out.txt"
    timeout_s = int(sys.argv[3]) if len(sys.argv) > 3 else 180
    deadline = time.time() + timeout_s
    buf = []
    started = False
    finished = False
    ser = serial.Serial(port, 115200, timeout=0.5)
    try:
        while time.time() < deadline:
            raw = ser.readline()
            if not raw:
                continue
            line = raw.decode("utf-8", errors="replace")
            if "<<<NOVSA_JSON_BEGIN>>>" in line:
                started = True
            if started:
                buf.append(line)
            else:
                sys.stderr.write(line)
            if "<<<NOVSA_JSON_END>>>" in line:
                finished = True
                break
    finally:
        ser.close()
    with open(out_path, "w") as fh:
        fh.write("".join(buf))
    sys.stderr.write("CAPTURE_DONE started=%s finished=%s bytes=%d\n" % (started, finished, sum(len(x) for x in buf)))
    return 0 if finished else 2

if __name__ == "__main__":
    sys.exit(main())
