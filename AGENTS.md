# AGENTS.md · reglas para cualquier agente que trabaje en este repositorio

Este repositorio es una herramienta del Flow of Work de SM. Las reglas valen para Antigravity (agy), Claude y
cualquier otro agente. Salen de las decisiones de SM del 15-12-2026 (`dev/fw-kaizen` DEC-6aad5e95 y DEC-517b6414).
Texto canónico: `~/Projects/dev/vault/020 PROYECTOS/fw-kaizen/diseno/AGENTS-herramientas.md`. Si este fichero
difiere del canónico, manda el canónico.

## Antes de planificar o de tocar nada

1. Lee `CURRENT_STATE.md` y `DECISIONS.md` de la cápsula dueña de este repositorio (línea «Cápsula», al final) y los
   de `dev/cadena-cientifica`.
2. Lee `COORDINACION.md`, en la raíz de este repositorio, y los encargos abiertos de la cápsula (`handoffs/H-NNN.md`).
3. Si lo que vas a proponer ya está decidido, cítalo por su id (`DEC-…`) en vez de proponerlo de nuevo. Si
   contradice una decisión, dilo y párate: arbitra SM.

## Quién hace qué

- Antigravity programa. Claude revisa por escrito. SM decide y fusiona.
- Una rama por ticket, en su propio worktree. Nadie hace commit directo en `main`. Solo SM fusiona. Solo SM hace
  push, o quien tenga su sí expreso para ese push.
- Cuando una rama está lista: entrada en `COORDINACION.md` con los commits, el comando de verificación y su salida.
  Claude contesta ahí con la revisión. Sin esa revisión escrita no se fusiona.
- Al cerrar una sesión no queda trabajo sin commit: commit en la rama del ticket (marcado WIP si no está acabado) y
  una línea en `COORDINACION.md` que diga qué falta.
- Cada commit lleva la marca del agente que lo hizo (línea `Co-Authored-By:` en el mensaje).

## Dónde vive cada cosa

- Encargos entre agentes: `handoffs/H-NNN.md` en la cápsula dueña, con el resultado al lado
  (`H-NNN.resultado.md`). Nada que otro agente o SM necesite se queda en la carpeta privada de un agente
  (`~/.gemini/…`, `~/.claude/…`).
- Planes: el plan rector de la cadena es `dev/cadena-cientifica/diseno/integracion-1.0.md` (I0–I5). No se abren
  planes con numeración paralela; lo nuevo entra como backlog de ese plan o de la cápsula dueña.
- Esquemas y mapas de arquitectura: HTML autocontenido en `diseno/` de la cápsula, sin Mermaid ni recursos de red.
- Tickets: `tickets.md` de este repositorio, con un criterio de éxito observable escrito antes del código.

## Límites

- Ningún dato real, ni anonimizado, en el repositorio ni en el contexto de un modelo en la nube: solo datos
  públicos o sintéticos (`dev/cadena-cientifica` DEC-16052e1a). No se abre `~/Projects/research/data/` ni ninguna
  zona privada (las que enumera `dev/cadena-cientifica/handoffs/H-001.md`).
- Ningún secreto en ficheros.
- Son contrato y no cambian sin avisar: subórdenes de la CLI, herramientas MCP, esquemas de salida y formatos de
  pack. Un cambio se anuncia en `COORDINACION.md` con la marca **CAMBIO DE CONTRATO**.
- Si un test falla, se arregla el código, no el test.

## Reglas propias de este repositorio

# AGENTS.md — CraftBio Rust House Rules (Aligned with storytold/craft-contrib)

1. **Never crash.** Non-test production code forbids `unsafe` (`#![forbid(unsafe_code)]`) and denies `clippy::unwrap_used`, `clippy::expect_used`, `clippy::panic`, `clippy::unimplemented`, `clippy::todo`, `clippy::unreachable`. Bound allocations and recursion; treat all external molecular/script input as hostile.
2. **Clean room.** Implement algorithms from published scientific specifications and observed behaviour. Never copy code or proprietary assets from PyMOL, ChimeraX, or Schrödinger.
3. **Rust only for native apps & libraries.** Zero Electron, Tauri, or handwritten JavaScript shells in native desktop binaries.
4. **Scientific honesty.** Clearly separate experimental crystal/cryo-EM data, computational predictions, and MD trajectories in provenance records.
5. **Reproducible builds.** Commit `Cargo.lock` and verify with `cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, and `cargo test --workspace`.

## Este repositorio

- **Cápsula:** `dev/craftbio-libs` (`~/Projects/dev/vault/020 PROYECTOS/craftbio-libs/`).
