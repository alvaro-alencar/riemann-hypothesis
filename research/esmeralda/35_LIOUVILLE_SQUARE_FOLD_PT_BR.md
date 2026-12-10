# Etapa 35 — Dobramento exato de Liouville e orçamento pontual de quadrados próprios

10/12/2026. Segunda iteração desta rodada. Continua a Etapa 34. Demonstrações em texto, incondicionais. Não é demonstração de Legendre ou RH, nem reivindicação de originalidade. Os resultados usam a mesma janela aberta, o kernel não negativo normalizado da Etapa 34, e Q fixo.

## 1. Dobramento exato dos pares de divisores

Se n²<l<(n+1)², em cada par d,l/d de divisores, exatamente um é <=n: se ambos fossem <=n teríamos l<=n²; se ambos fossem >=n+1 teríamos l>=(n+1)². Não há divisor igual a sqrt(l), pois l não é quadrado. Pela multiplicatividade completa de lambda, lambda(l/d)=lambda(l) lambda(d).

A identidade lambda*1=1_square, pareando divisores, dá

    (1+lambda(l)) A0(l)=0.

A identidade lambda*log=1_square*Lambda, provada na Etapa 31, pode ser escrita

    (lambda*log)(l)
       = sum_{d|l,d<=n} lambda(d)[log(l/d)+lambda(l) log d].

Se lambda(l)=1, o lado direito é log l A0(l)=0. Se lambda(l)=-1, é A(l). Logo em toda a janela,

    1_{lambda(l)=-1} A(l) = sum_{a²|l} Lambda(l/a²).

O lado direito é não negativo. A identidade vale também com fatores repetidos. Por exemplo, se exatamente um expoente de primo p é ímpar, e esse expoente é e, o lado direito vale ((e+1)/2) log p; se dois ou mais expoentes forem ímpares, ele se anula. Todos os expoentes pares só ocorrem em quadrados, fora da janela.

Defina

    E_Q(n)=sum_{(l,Q)=1,lambda(l)=1} W_n(l) A(l),
    S_Q(n)=sum_{(l,Q)=1} W_n(l) Lambda(l),
    R_Q(n)=sum_{a>=2,(a,Q)=1} sum_{m>=1,(m,Q)=1} Lambda(m) W_n(a² m).

Então A_Q=E_Q+S_Q+R_Q exatamente. A Etapa 34 fornece

    S_Q(n)=2 C_Q H-E_Q(n)-R_Q(n)+o_{Q,w}(H).

E_Q é uma soma ASSINADA, não uma contagem de semiprimos. Para semiprimo distinto l=pq, p<q, os divisores curtos são 1,p; A(l)=2 log p>0. Para quatro primos comparáveis em escala logarítmica, o mesmo coeficiente pode ser negativo (se log p_i/log l tendem a 1/4, os termos de pares de divisores que eventualmente entram no corte têm log(l/d²)=o(log l); os quatro termos de divisor primo somam aproximadamente -2 log l, dando A(l)=-log l+o(log l)). Não se pode supor que a contribuição par seja não negativa termo a termo.

## 2. Cota incondicional para quadrados próprios

**Proposição.** Para Q fixo, limsup R_Q(n)/H <= 4(C_Q-1). Note que C_Q=sum_{a>=1,(a,Q)=1} a^-2. O resultado vale para todo kernel w não negativo, contínuo e de integral 1 da Etapa 34. A constante 4 vem da desigualdade clássica de Brun-Titchmarsh e da escala de raiz quadrada. Não se afirma que seja ótima.

Fixe 0<delta<1/4, e separe a>n^delta. Contamos representações (a,m), não apenas os inteiros l=a² m. Para n^delta<a<=Y=floor(n^(2/3)), a soma dos números de múltiplos de a² na janela é <=H sum_{a>n^delta} a^-2+Y=O(n^(1-delta)+n^(2/3)). Para a>Y, temos m<=b/(Y+1)²=O(n^(2/3)). Para cada m, a deve estar em (n/sqrt(m),(n+1)/sqrt(m)), intervalo de comprimento <=1, com no máximo um inteiro. Isso limita a soma também nesta faixa por O(n^(2/3)). Cada contribuição de R_Q é <=||w||inf log b, de modo que a faixa a>n^delta é o_{delta,w}(H), incondicionalmente.

Para 2<=a<=n^delta, retire primeiro m que sejam potências próprias de primos. Para expoente k>=2, o intervalo de bases é ((n/a)^(2/k),((n+1)/a)^(2/k)). Seu comprimento é <=1 pela concavidade de x^(2/k) para x>=1, ou diretamente pela fórmula para k=2. Há O(log n) expoentes possíveis e contribuição de peso O_w(log n) por potência. Portanto o total sobre a<=n^delta é O_w(n^delta log² n)=o(H). Esse argumento também inclui qualquer repetição de representação; não depende de RH.

Restam m primos. Fixe M inteiro positivo e particione [X,b] em M subintervalos iguais de comprimento H/M. Para cada a<=n^delta, o intervalo de m correspondente a cada subintervalo tem comprimento h_a=H/(M a²), que tende uniformemente a infinito. A desigualdade de Brun-Titchmarsh de Montgomery-Vaughan para módulo 1 afirma pi(y+h)-pi(y)<=2h/log h para h>1. Referência: O. Ramaré, Sieve bounds, seção 16.1 das notas TME-EMT, https://ramare-olivier.github.io/TME-EMT/Articles/Art14.html (o enunciado também foi recuperado no PDF https://ramare-olivier.github.io/TME-EMT/Latex/booklet.pdf, página 91). Usamos apenas a desigualdade clássica.

Multiplicando pela cota log(b/a²) para log m, temos, uniformemente em a<=n^delta,

    2 log(b/a²)/log(H/(M a²))
        <= 4(1-delta)/(1-2delta)+o_{M,delta}(1).

Isso segue de log a/log n em [0,delta] e da monotonicidade de (1-t)/(1-2t). Majorando W pela sua altura em cada subintervalo e somando, obtemos

    sum_{m primo} W_n(a²m) log m
      <= [4(1-delta)/(1-2delta)+o(1)] (H/a²) D_M(w),

onde D_M(w) é a soma de Darboux superior do kernel w na partição de [0,1] em M partes. A condição (m,Q)=1 só reduz a contribuição. A condição (a,Q)=1 é mantida e a soma de 1/a² é <=C_Q-1. Tome limsup em n, depois M->infinito (D_M(w)->1), e por último delta->0. As faixas removidas são o(H) para delta fixo. Isso prova a proposição. Não se usa uma estimativa de primos em intervalos curtos com constante 1.

## 3. Condição necessária para lacunas

Se não há primo na janela, S_Q=O_w(log n loglog n)=o(H), pois não há quadrados e para cada expoente e>=3 há no máximo uma base inteira com potência e no intervalo aberto; o peso log p<=log b/e, e a soma de 1/e até O(log n) é O(loglog n). Pela identidade da seção 1 e a cota da seção 2, toda eventual lacuna suficientemente grande deve satisfazer

    E_Q(n) >= (4-2 C_Q-o(1)) H.

Equivalentemente, uma cota limsup E_Q/H < 4-2 C_Q para Q fixo bastaria para provar Legendre assintótica INCONDICIONALMENTE. Ainda não se demonstrou tal cota. Não se afirma que o limite de E_Q/H exista, nem que suas flutuações sejam pequenas em cada n. Para Q produto dos primos <=z (z fixo), C_Q-1<=sum_{a>z}a^-2<=1/z para z inteiro. Assim a barreira pode ser aproximada de 2 H escolhendo Q primeiro e depois n grande. Não se permite fazer Q depender de n na Etapa 34. Para Q=210, 2 C_Q=2.062545899..., 4(C_Q-1)=0.125091799..., 4-2 C_Q=1.937454100....

Este resultado não supera a barreira de paridade: isola-a em E_Q com um orçamento explícito depois de uma assíntota pontual incondicional para A_Q e da remoção controlada dos quadrados próprios. Não confundir a margem do termo principal com uma margem já demonstrada para S_Q. Para o enunciado completo de Legendre, ainda seriam necessários uma cota pontual suficiente e um limiar efetivo com verificação finita.

## 4. Testes realmente executados

Código: research/esmeralda/centered_divisor_test.py, somente biblioteca padrão Python.

    python research/esmeralda/centered_divisor_test.py --test
    python research/esmeralda/centered_divisor_test.py

8/8 testes aprovados em 0.267 s no ambiente local. Verificados em aritmética inteira e racional: dobramento dos divisores (incluindo potências repetidas), convolução de quadrados, identidade de restrição coprima, fatoração segmentada, coeficientes de primos e semiprimos, limite de contagem de representações quadradas, produto de Euler local em 1 e identidade ponderada de paridade. Os logaritmos foram substituídos por pesos aditivos inteiros nos testes exatos, não nos relatórios numéricos. A avaliação das fases recíprocas e os logs dos relatórios são em ponto flutuante. Nenhum teste certifica o lema de Kátai, o erro de Mertens, a assíntota, a desigualdade de Brun-Titchmarsh ou Legendre.

Hash Git do código local efetivamente executado: 18216f560e5c1a7577b68bc6be44dfb346ceed5f.

Foram fatoradas as cinco janelas n=128,512,2048,8192,32768, para Q=1,30,210. A última termina em 32769²=1073807361. Não se realizou crivo integral até esse número; a fatoração é segmentada somente nas janelas, usando os primos até n+1. Os pesos do relatório são w(v)=30 v²(1-v)². Tabela para Q=210:

| n | A_Q/H | E_Q/H | parte ímpar/H | S_Q/H | R_Q/H |
|---:|---:|---:|---:|---:|---:|
|128|1.72136886|0.78562851|0.935740353|0.91383373|0.0219066225|
|512|1.86087482|0.862850599|0.99802422|0.979986415|0.0180378049|
|2048|2.00563831|0.990716246|1.01492207|0.987575479|0.0273465899|
|8192|2.0306495|1.0607651|0.969884394|0.942068028|0.027816366|
|32768|2.04380688|1.01772834|1.02607854|0.990586717|0.0354918236|

A coluna S_Q inclui potências próprias, que nessas amostras têm peso zero para Q=210. O valor teórico de A_Q/H é 2.062545899..., a cota assintótica de R_Q/H é 0.125091799..., e uma eventual lacuna exigiria E_Q/H>=1.9374541-o(1). Nenhuma amostra constitui verificação dessa desigualdade assintótica; a diferença observada em relação ao limiar não fornece garantia para outras janelas.

No mesmo experimento, a correlação da fase beta n²(1/p-1/q)/m para beta=1,p=2,q=3, eta=1/2, com ambos pm e qm em [eta n,n], normalizada por sqrt(n), foi 0.288732147, 0.27631538, 0.273447962 e 0.271439708 em n=1024,4096,16384,65536. Essa é somente uma ilustração finita da etapa de van der Corput; a prova do lema usa todos os pares fixos e os limites sucessivos.

## 5. Decisão de pesquisa

O ganho real desta rodada é a assíntota pontual de uma soma divisora centrada até o corte crítico, sem assumir RH, graças à ortogonalidade multiplicativa das fases recíprocas. A decomposição de paridade indica exatamente qual soma permanece. Não há nova estimativa superior dessa parcela E_Q. A próxima tentativa deve investigar os sinais e agrupamentos dos coeficientes de E_Q, com um critério que não descarte a informação do fator lambda(l); uma média quadrática isolada da escala da Etapa 33 não bastará. Prioridade científica não estabelecida; revisão independente e formalização em Lean pendentes.

Main e prova upstream preservadas. Nenhum merge, PR, build remoto ou gasto externo iniciado. A auditoria formal de RH é tarefa distinta. Legendre permanece em aberto.
