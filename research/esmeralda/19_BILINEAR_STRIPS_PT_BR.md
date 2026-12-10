# Etapa 19 — Controle de faixas bilineares estreitas por crivo e fases recíprocas

10/12/2026. Terceira iteração da mesma rodada. Ganho quantitativo sobre porções do resíduo de Vaughan, não cota de todo o Tipo II. Demonstrações em texto, sem certificação Lean e sem reivindicação de originalidade. A estimativa de pares desta etapa é incondicional; sua aplicação à redução da Etapa 17 assume RH.

## 1. Proposição de contagem

Fixe 0<c<1/20, X=n², H=2n+1, b=X+H, z=n^c. Para A,B reais com n^c<=A<=B<=n+1, seja

    P(A,B)=# {(a,m) inteiros positivos: A<=a<=B, X<am<=b,
                                    P^-(am)>z}.

Uniformemente em A,B, afirmamos

    P(A,B) <<_c H log(B/A)/(log n)^2
                  + n^(1-3c/16) log³(2n).

O segundo termo é o(n/log n). Não se afirma uma assíntota para pares de primos, somente uma cota superior de pares de inteiros sem fatores pequenos. A seguir se prova a cota utilizando o lema fundamental do crivo combinatório na dimensão 2, o teste de segunda derivada de van der Corput e a desigualdade de Erdős–Turán.

## 2. Contagem com divisibilidade em cada fator

Tome D'=n^(c/16) e q1,q2<=D'. Defina

    C(q1,q2)=sum_{A<=a<=B, q1|a}
                [floor(b/(a q2))-floor(X/(a q2))].

Os termos principais são H/(q1 q2) log(B/A)+O(H/A), por soma harmônica (inclui arredondamento dos extremos). Para a diferença de pisos, precisamos controlar as somas de partes fracionárias centradas de Y/(q1 q2 j), para Y=X ou b, j no intervalo [A/q1,B/q1].

Particione j em O(log n) intervalos diádicos, j~M. Em cada um, para inteiro ell>=1, f(j)=ell Y/(q1 q2 j) satisfaz f''~ell Y/(q1 q2 M³). O teste de segunda derivada dá

    |sum_j exp(2pi i f(j))|
      << (ell Y/(q1 q2 M))^(1/2)
                  + (q1 q2 M³/(ell Y))^(1/2)
      << ell^(1/2) n^(1-c/2) + ell^(-1/2) n^(1/2+c/32).

Usamos q1 M >> A>=n^c e M<<n/q1. As constantes são uniformes; para intervalos curtos usa-se a mesma cota ou a trivial. Referência: Montgomery e Vaughan, Multiplicative Number Theory II, Teorema 16.7,
https://assets.cambridge.org/97810094/45054/excerpt/9781009445054_excerpt.pdf (enunciado textual conferido na página 8 do excerto; a ferramenta de screenshot retornou erro de acesso). Para Erdős–Turán, ver O. Ramaré, Discrepancy estimates, Lema 6, https://ramare-olivier.github.io/Maths/Discrepancy-V_5.pdf ; usamos sua forma clássica.

Pela desigualdade de Erdős–Turán, a soma de partes fracionárias menos 1/2 em cada bloco é de módulo no máximo uma constante vezes

    N_block/(K+1) + sum_{1<=ell<=K} |sum_j exp(2pi i f(j))|/ell,

pois a parte fracionária é integral de indicadores de intervalos da circunferência. Escolha K=floor(n^(c/4)). O primeiro termo é O(n^(1-c/4)); o segundo, usando as duas parcelas acima, é O(n^(1-3c/8)+n^(1/2+c/32)). Somando os blocos, e absorvendo o erro H/A, segue

    C(q1,q2)= H/(q1 q2) log(B/A)
                    + O(n^(1-c/4) log(2n)).

Isso é uniforme inclusive em bandas estreitas A,B. Não se aplicou o teste de segunda derivada diretamente aos coeficientes de Möbius; ele controla a contagem sem pesos.

## 3. Crivo de dimensão 2 para o produto

Para d livre de quadrados, d<=D', denote C_d a contagem de pares da caixa anterior com d|am, sem outras restrições. Em cada p|d use

    1_{p|am} = 1_{p|a}+1_{p|m}-1_{p|a,p|m}.

Expandindo, há 3^omega(d) termos +/- C(q1,q2), com q1,q2|d. Os termos principais multiplicam por

    g(d)=prod_{p|d}(2/p-1/p²).

Logo C_d=g(d) H log(B/A)+O(3^omega(d) n^(1-c/4) log(2n)). Escolha uma constante s0 suficientemente grande e z'=D'^(1/s0)<=z. Aplique o crivo superior do lema fundamental (Etapa 17) ao conjunto de pares com produto sem fatores primos <=z'. O crivo superior majora também P(A,B). Com coeficientes de módulo <=1 e a densidade g,

    P(A,B) <= O(H log(B/A)/(log z')²)
                 + O(n^(1-c/4) D' log³(2n)).

Como log z'=(c/(16s0)) log n, segue a proposição. A constante implícita pode crescer muito quando c diminui; não se deve usar uniformidade em c->0. O resultado dá ganho para faixas de pequena largura LOGARÍTMICA, sem assumir cancelamento de Mobius.

## 4. Aplicação ao resíduo e à faixa central

Na soma bilinear de Vaughan restrita a P^-(rm)>n^c, ambos os fatores são >z e min(r,m)<=n+1. Se min(r,m) pertence a [A,B], o número de pares ordenados é <=2 P(A,B). O peso individual satisfaz |mu(r) alpha_V(m) W(rm)|<=||W||_infty log b. Portanto o módulo da contribuição (e mesmo a soma de módulos) nessa faixa é

    <<_{c,W} H log(B/A)/log n + o(n).

Em particular, para expoentes fixos c<=a0<=a1<=1 e A=n^a0,B=n^a1 (ou B=n+1 se a1=1), a cota é O_{c,W}((a1-a0)H)+o(n). Para r na faixa [n^(1-lambda),n^(1+lambda)], com lambda>0 fixo e 1-lambda>=c, temos min(r,m)>=n^(1-lambda) e min(r,m)<=n+1. Logo

    sum_{r na faixa, rm na janela, P^-(rm)>z} |mu(r)alpha_V(m) W(rm)|
        <<_{c,W} lambda H + o(n).

Isso vale independentemente do corte r>R, que pode ser mantido. Para uma tolerância dada, uma vez fixado c pela Etapa 17, pode-se escolher lambda suficientemente pequeno para que o lado direito seja menor que a tolerância vezes H para n grande. O resultado não permite eliminar toda a faixa de transição [R,n], pois c depende do corte de crivo e a constante pode ser grande. Tampouco controla todos os pares imbalanced restantes. Uma união finita de bandas de pequena largura total em log n pode ser descartada, com a constante fixa e a soma finita de erros o(n).

**Conclusão das três iterações:** para tolerância total arbitrariamente pequena fixa, sob RH, reduzimos S(n)-H a uma soma sobre produtos livres de quadrados com fatores primos >n^c, quantidade limitada de fatores e sem as bandas estreitas escolhidas. Cancelamos exatamente os coeficientes descritos na Etapa 18. A parte residual, incluindo semiprimos e configurações multiplicativas não eliminadas, ainda pode ter massa negativa de ordem H. Nenhuma margem de positividade para S foi provada. Não se reivindica que a combinação dos lemas clássicos seja inédita.

## 5. Testes efetivamente realizados

Código: research/esmeralda/rough_strip_test.py, somente biblioteca padrão Python.

    python research/esmeralda/rough_strip_test.py --test
    python research/esmeralda/rough_strip_test.py

Executamos os seis testes inicialmente; revisamos o teste probabilístico para incluir polinômios não negativos com coeficientes e covariâncias negativas, e reexecutamos. Resultado final: 6/6 aprovados em 0.022 s. Identidades da dilatação de tau, sinal do segundo termo, inclusão-exclusão para múltiplos em pesos assinados, expansão de divisibilidade do produto, contagem de divisores quadrados e cancelamento de fator primo dominante foram verificadas exatamente (inteiros e frações). A avaliação de von Mangoldt usa logs flutuantes.

Hash Git local do arquivo de código final executado: d7f119fdf78ea77f952bc8cd8efa66efcae6e42b.

Relatório com fatoração exata dos inteiros nas janelas n=128..4096, usando cortes ILUSTRATIVOS R=floor(n^0.7), V=floor(n^0.2), z=7, lambda=0.08, kernel k=6. Não são os parâmetros assintóticos dos teoremas. A coluna central mede a soma absoluta dos produtos, não o módulo do resíduo assinado nessa faixa. O número de casos não livres de quadrados e de coeficientes exatamente nulos é contagem de inteiros.

| n | S/H | B/H | B_rough/H | faixa central absoluta/H | rough não livres de quadrados | compostos com fator dominante e coeficiente nulo |
|---:|---:|---:|---:|---:|---:|---:|
|128|0.85318306|-0.16690400|-0.66367426|0.08720389|3|0|
|256|1.03590150|0.16903458|-0.48667392|0.15213372|2|0|
|512|1.02029936|0.11337998|-0.51189238|0.34189800|5|0|
|1024|1.05446063|0.05962788|-0.45218625|0.28624347|13|0|
|2048|0.98298519|0.04013184|-0.50518818|0.39745292|26|6|
|4096|1.04333564|-0.03639206|-0.34600817|0.56061632|56|27|

Os dados mostram que uma faixa central ilustrativa pode ser grande em escala finita; a proposição exige lambda escolhida após c e a constante, e n suficientemente grande. Não usar os exemplos como certificação ou extrapolação da cota assintótica. Não houve cálculo efetivo de eta, c, lambda ou do limiar final. A última janela tem extremo superior 4097²=16.785.409; fatoramos apenas os inteiros das seis janelas, não executamos um crivo integral até esse limite.

## 6. Decisão para a próxima investigação

O resíduo agora tem estrutura multiplicativa de comprimento limitado; as próximas tentativas devem buscar uma estimativa com sinal para suas configurações de fatores (por exemplo, via extração de primos e análise bilinear de fases recíprocas com pesos multiplicativos). A cota de Matomäki–Teräväinen (JEMS 25, 2023, DOI 10.4171/JEMS/1205, https://ems.press/journals/jems/articles/4411198 ) para Mobius em TODOS os intervalos de expoente >0.55 não cobre automaticamente a nossa faixa crítica, como já observado na Etapa 15. Não se demonstrou um novo resultado de cancelamento de Mobius. O crivo superior sozinho não fornece uma cota inferior suficiente de primos; não confundir a remoção de algumas configurações com a resolução de Legendre.

As três etapas foram feitas em uma rodada de execução, sem solicitar aprovação intermediária. Não houve execução contínua garantida por uma hora nem trabalho em segundo plano. Main e arquivos da prova upstream preservados, nenhum merge, PR upstream ou gasto remoto iniciado. Formalização Lean, auditoria independente da demonstração original e revisão de originalidade continuam pendentes.
