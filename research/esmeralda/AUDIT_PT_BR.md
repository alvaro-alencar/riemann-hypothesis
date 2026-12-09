# Auditoria exploratória: ponte entre Riemann e intervalos curtos

**09/12/2026 — branch de pesquisa independente.** Não é uma contribuição aprovada pelo upstream, não modifica a prova formal, não reivindica descoberta original nem prova da conjectura de Legendre. O material público desta branch não reproduz manuscritos privados.

## 1. Baseline reproduzível

- Fork de leanprover-community/riemann-hypothesis; commit base 0799eb736d828bc0009fa33d0c82c3e8db1fd56b.
- Lean: v4.37.0-rc1.
- Mathlib: 31ce06eaadf4a200c0e1407c5f10953cf606b8f8.
- TauCeti: 1fb0789b2d6f20cffded6f99a9f4739c45dbb791.
- Upstream: execução de build com conclusão success para o commit base: https://github.com/leanprover-community/riemann-hypothesis/actions/runs/48299644406
- Essa execução é evidência do CI upstream, não uma compilação independente nossa. Lean, Lake e Elan não estavam instalados no ambiente local de auditoria. Nenhum build remoto foi iniciado.

## 2. Mapa da prova lida

    Theorems A, B, C
          |
          v
    star_inequality
          |
          v
    Data.primeRemainder_le
          |
          v
    eventually_primeRemainder_le_mul_rpow
          |
          v
    LFunction_ne_zero_of_primeRemainder_le
          |
          v
    New.grh
          |
          v
    New.zeta_zeros_on_line
          |
          v
    riemannHypothesis

Referências fixadas no commit base:

- [Main.lean, linhas 8–26](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/Main.lean#L8-L26): os cinco teoremas finais.
- [MainInequality, linha 135](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/MainInequality.lean#L135): m * totalRemainder <= f * a * logB^5.
- [OneSidedBound, linha 52](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/OneSidedBound.lean#L52): desigualdade intermediária em dois cortes.
- [OneSidedBound, linha 137](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/OneSidedBound.lean#L137): cota unilateral, eventual, com q múltiplo de 18480 e d primo congruente a q/2 - 1 mod q.
- [Criterion](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Zeros/Criterion.lean): lema de Landau e torções quadráticas comparam multiplicidades e excluem zeros à direita.
- [PrimeError, linhas 76–99](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Zeros/PrimeError.lean#L76-L99): definição do resíduo e 0 <= lambda(k) <= 2 Lambda(k).
- [PrimeError, linha 184](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Zeros/PrimeError.lean#L184): identidade da parte positiva.
- [Challenge.lean](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/Challenge.lean): os sorry são deliberadamente a especificação do Comparator, não a demonstração de Main. A ausência de axiomas não autorizados nas dependências transitivas ainda não foi verificada independentemente.

## 3. Identidade de localização — demonstrada algebricamente, ainda não em Lean

Fixe q, d admissíveis e escreva lambda(k) = Lambda(k) (1 - (k/d)) 1_{k=1 mod q}. Para u > 0,

    A(u) = sum_k lambda(k) (1/k-u)_+
         = -(log u)/phi(q) + c_q + R_q(1/u).

Cada soma é finita. Para a < b positivos, escreva u_- = 1/b, u_+ = 1/a,
u_0 = (u_-+u_+)/2 e delta = (u_+-u_-)/2 > 0.

Defina D2 f = f(u_-) - 2 f(u_0) + f(u_+).

Para todo t real,

    (t-u_-)_+ - 2(t-u_0)_+ + (t-u_+)_+
    = (delta - |t-u_0|)_+.

**Prova:** em t <= u_- ou t >= u_+, o lado esquerdo é zero. Nos dois intervalos internos é, respectivamente, t-u_- e u_+-t, que coincidem com o lado direito.

Substituindo t=1/k e dividindo por delta, obtemos a janela triangular recíproca

    W_{a,b}(k) = (1 - |1/k-u_0|/delta)_+.

Ela é positiva exatamente quando a < k < b, é nula nos extremos e satisfaz 0 <= W <= 1. Portanto,

    sum_k lambda(k) W_{a,b}(k)
      = [A(u_-)-2 A(u_0)+A(u_+)]/delta
      = M_{a,b} + D2[R_q(1/u)]/delta,

onde

    M_{a,b} = log(u_0²/(u_-u_+))/(phi(q)*delta)
            = log(1+delta²/(u_-u_+))/(phi(q)*delta).

Para a=x, b=x+h, h=o(x), M_{a,b} ~ h/(2 phi(q)).
A janela é uma combinação exata dos pesos já usados no upstream; não é idêntica ao kernel suave do projeto Legendre. Pode ser ponto de partida para superposições de janelas. A identidade de diferenças de partes positivas é elementar; originalidade não foi estabelecida.

## 4. Obstáculo quantitativo

Se h ~ sqrt(x), delta = h/(2ab) ~ (1/2)x^(-3/2).
O termo principal ANTES da divisão por delta é da ordem de x^(-1), para q fixo.

O upstream fornece apenas R_q(y) <= (128 phi(q)+32) y^(-1/2+epsilon), eventualmente. Isso não fornece limite inferior para D2 R. Mesmo uma estimativa bilateral hipotética de mesma magnitude, aplicada separadamente nos três cortes pela desigualdade triangular, só fornece O(x^(-1/2+epsilon)) antes da divisão, muito maior que o termo principal. Depois de dividir por delta, o erro seria O(x^(1+epsilon)), contra um termo principal O(sqrt(x)).

A falha é da transferência ingênua, não uma refutação da prova RH ou uma impossibilidade de toda estratégia de localização. É necessário controle correlacionado da segunda diferença.

## 5. Um alvo suficiente para Legendre

Tome a=n² e b=(n+1)², n>=2. Não há quadrado inteiro no intervalo aberto. Para cada expoente k>=3, a concavidade de t^(2/k) garante que no máximo um inteiro p satisfaz n²<p^k<(n+1)². Assim a contribuição de potências próprias, mesmo com o peso lambda<=2 Lambda, é no máximo

    2 B_n,  B_n = log(b) sum_{3<=k<=floor(log_2(b-1))} 1/k
                = O(log n log log n).

Se conseguirmos provar, para parâmetros admissíveis fixos e todo n suficientemente grande,

    D2[R_q(1/u)] > -delta*(M_{a,b}-2B_n),

então a soma ponderada excede a contribuição máxima das potências próprias; existe um primo no intervalo. A afirmação é um ALVO suficiente, não um lema já estabelecido. Uma estimativa de tipo o(x^(-1)) para a segunda diferença seria ainda mais forte e suficiente para n grande. Para todos os n é necessário limiar efetivo e verificação finita; n=1 é imediato.

## 6. Testes e próximos passos

Executado localmente: python research/esmeralda/localization_test.py
Resultado: 4/4 testes aprovados. Identidade e suporte verificados com Fraction para n=2..50 e inteiros próximos de cada janela; identidade de soma para n=2..30 com pesos racionais artificiais. Também foi testada a escala do termo principal e um exemplo abstrato que ilustra a insuficiência de uma cota unilateral sobre três valores. Não são testes dos teoremas do Lean nem dos zeros de zeta.

Próximos passos:
1. Formalizar o lema de partes positivas em Lean e a identidade de soma finita; checar com a toolchain fixada.
2. Investigar se as identidades de PrimeSums e a comparação de covolumes admitem uma versão com três cortes próximos.
3. Identificar exatamente quais hipóteses de admissibilidade impedem esse regime e se existe uma variante com constantes uniformes. Não substituir escalas por conveniência.
4. Auditar Comparator e axiomas. Em checkout limpo do baseline: lake exe cache get; lake build; consultar os scripts de Comparator e executar #print axioms para os cinco teoremas finais, num ambiente com recursos suficientes.
5. Antes de propor contribuição à comunidade, seguir TASKS.md, reservar tarefa e aguardar concessão. Esta branch de pesquisa não é uma PR para o upstream.

Laboratório numérico independente: https://github.com/alvaro-alencar/legendre-e-oppermann/tree/research/esmeralda-riemann
