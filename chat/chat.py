#!/usr/bin/env python3
# chat.py — lokální CLI nad Claude Messages API (vlastní klíč = metered).
# Klíč se NEčte z tohoto souboru, ale z prostředí / ze sousedního .env.
# Vše (kód, historie, system prompt) zůstává u tebe; ven jde jen API request.
import os
import sys
from pathlib import Path

# --- načtení klíče: env má přednost, jinak ./.env vedle skriptu --------------
def load_env() -> None:
    env = Path(__file__).with_name(".env")
    if "ANTHROPIC_API_KEY" in os.environ or not env.exists():
        return
    for line in env.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        os.environ.setdefault(k.strip(), v.strip().strip('"').strip("'"))

load_env()
KEY = os.environ.get("ANTHROPIC_API_KEY")
if not KEY:
    sys.exit("Chybí ANTHROPIC_API_KEY. Vlož ho do chat/.env (viz .env.example) "
             "nebo export ANTHROPIC_API_KEY=sk-ant-...")

try:
    from anthropic import Anthropic
except ImportError:
    sys.exit("Chybí balík 'anthropic'. Nainstaluj:  pip install anthropic")

# --- konfigurace -------------------------------------------------------------
MODEL = os.environ.get("CHAT_MODEL", "claude-sonnet-4-6")  # opus-4-8 na těžké věci
MAX_TOKENS = int(os.environ.get("CHAT_MAX_TOKENS", "4096"))
TOKEN_CAP = int(os.environ.get("CHAT_TOKEN_CAP", "200000"))  # tvrdý strop / session
SYSTEM = ("Jsi stručný technický asistent pro CFD a C++. "
          "Odpovídáš česky, bez vaty, s důrazem na trade-offy.")

client = Anthropic(api_key=KEY)


def main() -> None:
    system = SYSTEM
    history: list[dict] = []
    used_in = used_out = 0
    print(f"[{MODEL}]  /reset · /sys <text> · /stat · Ctrl-C = konec")
    while True:
        try:
            user = input("\n› ").strip()
        except (EOFError, KeyboardInterrupt):
            print()
            break
        if not user:
            continue
        if user == "/reset":
            history.clear(); print("(historie smazána)"); continue
        if user == "/stat":
            print(f"(session: {used_in} in + {used_out} out tokenů; "
                  f"strop {TOKEN_CAP} out)"); continue
        if user.startswith("/sys "):
            system = user[5:]; print("(system prompt změněn)"); continue
        if used_out >= TOKEN_CAP:
            print(f"(dosažen strop {TOKEN_CAP} out tokenů — /reset nebo zvyš CHAT_TOKEN_CAP)")
            continue

        history.append({"role": "user", "content": user})
        print()
        reply = ""
        try:
            with client.messages.stream(model=MODEL, max_tokens=MAX_TOKENS,
                                        system=system, messages=history) as stream:
                for chunk in stream.text_stream:
                    sys.stdout.write(chunk); sys.stdout.flush()
                    reply += chunk
                usage = stream.get_final_message().usage
        except Exception as e:
            print(f"\n[chyba API]: {e}", file=sys.stderr)
            history.pop()  # neukládej neúspěšný tah
            continue
        used_in += usage.input_tokens
        used_out += usage.output_tokens
        print(f"\n  · {usage.input_tokens} in / {usage.output_tokens} out "
              f"(session {used_in}/{used_out})")
        history.append({"role": "assistant", "content": reply})


if __name__ == "__main__":
    main()
