# Etapa 40 — Inversão quadrática exata e assíntota pontual sem o termo de quadrados próprios

10/12/2026. Base 267bd275cf01ad5d551bfa56c29be8b14c48bedf (Etapa 39). Demonstração em texto, incondicional, sujeita a revisão independente. Não é prova de Legendre, RH ou reivindicação de originalidade. A contribuição desta rodada é eliminar exatamente, na projeção de paridade ímpar, a convolução por quadrados da Etapa 35, e provar a assíntota do coeficiente corrigido, sem usar Brun–Titchmarsh para subtrair um orçamento positivo. Isso altera o coeficiente da paridade par; não é uma melhora numérica para o antigo E_Q sem uma comparação adicional.

## 1. Identidade aritmética

Para todo inteiro t>=1 defina

    A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²),
    C(t)=sum_{a²|t} mu(a) A(t/a²).

No intervalo aberto entre n² e (n+1)², A é exatamente o da Etapa 34. Para t não quadrado, a complementação d<->t/d e lambda*log=1_square*Lambda dão (Etapa 35)

    (1-lambda(t))/2 A(t) = sum_{a²|t} Lambda(t/a²).

Se t não é quadrado, nenhum t/a² o é, e lambda(t/a²)=lambda(t). A função mu suportada em quadrados é a inversa, para convolução de Dirichlet, do indicador dos quadrados. Logo

    (1-lambda(t))/2 C(t) = Lambda(t), t não quadrado.

Em particular a identidade retém as potências próprias de primo de expoente ímpar, mas não qualquer contaminação do tipo a² p. A prova não supõe primalidade de t. Para quadrados a projeção acima não recupera Lambda e não será usada.

Há também uma fórmula direta, sem somar separadamente a²:

    C(t)=sum_{r s=t,r<s} lambda(r) 2^omega(gcd(r,s)) log(s/r).

De fato, para cada representação t=a²dm, d<m, ponha r=ad,s=am; então a|gcd(r,s). A soma dos pesos mu(a)lambda(r/a) é lambda(r) sum_{a|gcd(r,s)} mu²(a), igual ao fator indicado. Aqui omega conta fatores primos distintos. Se t é livre de quadrados, C(t)=A(t). Para fatores repetidos, o peso não é o mesmo; a correção pode ter ambos os sinais em princípio.

## 2. Teorema de soma centrada corrigida

Fixe Q inteiro positivo, independente de n. Seja X=n², H=2n+1, b=(n+1)², w(v)=30v²(1-v)² em [0,1] e zero fora, W_n(t)=w((t-X)/H). Defina

    C_Q^*(n)=sum_{(t,Q)=1} W_n(t) C(t),
    E_Q^*(n)=sum_{(t,Q)=1,lambda(t)=1} W_n(t) C(t).

**Proposição.** Quando n tende a infinito sobre TODOS os inteiros,

    C_Q^*(n) = 2H + O_Q(H/sqrt(log log n)),
    S_Q(n) + E_Q^*(n) = C_Q^*(n) exatamente,

onde S_Q(n)=sum_{(t,Q)=1} W_n(t)Lambda(t). Não há dependência do termo principal em Q. A segunda igualdade vem da seção 1, pois W_n anula-se nos quadrados da fronteira.

A dificuldade na prova da primeira igualdade não é a inversão formal, mas sua validade uniforme: aplicar a Etapa 34 a cada a fixo e trocar o limite com a soma infinita sem controlar as caudas não seria legítimo. A seguir obtemos um erro somável em a e controlamos a cauda com Shiu.

## 3. Soma reescalada: prova uniforme

Ponha T=floor((log n)^24), L=log log n e, para 1<=a<=T,

    U=n/a, X_a=U², H_a=H/a²,
    J_a=integral_0^1 w(v) log(X_a+H_a v) dv,
    F_a=sum_{(t,Q)=1} W_n(a² t) A(t),
    c_Q=zeta(2) prod_{p|Q}(1-p^-2).

Afirmamos uniformemente em a<=T

    F_a = 2 c_Q H_a
          + O_Q(n a^(-3/2)/sqrt L
                 + H_a (1+L)/(log n)^4
                 + n/(log n)^60).

Constantes dependem do kernel fixado. Como n/a e (n+1)/a não contêm inteiro entre si (a inteiro), o corte d²<t em toda a janela reescalada equivale a d<=floor(n/a). Escrevendo t=dm, o peso logarítmico é log(t/d²). Use lambda_Q(d)=lambda(d)1_{(d,Q)=1}, inclusão-exclusão na variável m coprima com Q, e para cada e|Q aplique Poisson em m=e j. Obtém-se a soma exterior sobre d<=U de

    lambda_Q(d) H_a/(ed) sum_{h em Z} exp(-2 pi i h X_a/(ed))
                      ghat_d(h H_a/(ed)),
    g_d(v)=w(v) log((X_a+H_a v)/d²).

Os fatores mu(e) são externos. O modo zero é

    H_a rho_Q sum_{d<=U} lambda_Q(d)/d [J_a-2log d],
    rho_Q=phi(Q)/Q.

Como J_a=2log U+O(1/n), e U>=n/T, as caudas de Mertens da Etapa 34 são O_{Q,A}((log n)^-A) para cada A fixo, uniformemente em a. Usando F_Q'(1) como na Etapa 34, o modo zero é 2c_Q H_a+O_{Q,A}(H_a(log n)^-A). Não se perde a uniformidade pelo fator log U, pois escolhemos a potência da cota de cauda uma unidade maior.

Para o restante, seja R um bloco diádico da variável d, com d~R, e

    L_R=1+|log(U/R)|, x=R/H_a.

As integrações por partes em v da Etapa 39 (até terceira ordem; w e w' anulam-se nos extremos) dão, para a amplitude de cada modo h,

    sup |a_h| + var(a_h) <<_Q x^-1 L_R (1+|h|/x)^-2,

onde a_h(d)=H_a/(ed) ghat_d(hH_a/(ed)), no bloco ou subintervalo. As constantes são uniformes: H_a/X_a=H/n² é O(1/n), independentemente de a, e as derivadas em d trazem apenas fatores 1/R. Consequentemente

    V_R := L_R² min(x²,x^-1),
    sum_{h!=0} sup |a_h|² <<_Q V_R.

A última afirmação resulta de somar h^-4 se x<=1 e de comparar a soma de (1+h/x)^-4 com uma integral se x>=1.

Para d<=H_a/(log n)^2, basta a cota absoluta dos modos não nulos, O_Q((d/H_a)(1+log(U/d))) por d. A soma vale O_Q(H_a(1+L)/(log n)^4), pois U/H_a=a n/H<=T, e a soma ponderada de d log(Y/d) até Y é O(Y²), com Y=H_a/(log n)^2. Em particular nenhum argumento de Kátai será aplicado a valores pequenos de d.

Nos demais blocos, n/(log n)^51 << R <= U <= n. Escolha K=floor((log n)^60), P=floor(n^(1/16)) e o conjunto de primos K<p<=P, S=sum_p 1/p~L. Corte os modos não nulos em |h|<=K. A cauda, pela mesma integração por partes, é O_Q(d(1+log(U/d))/(H_a K)) por d, logo O_Q(U²/(H_a K))=O_Q(n/K) por a.

Resta demonstrar no bloco a cota

    |sum_d lambda_Q(d) sum_{0<|h|<=K} a_h(d) exp(-2 pi i h X_a/(ed))|
          <<_Q R sqrt(V_R/L).

Reproduzimos o orçamento da Etapa 39 com os parâmetros polilogarítmicos novos. Denote a função truncada com suporte do bloco por z(d). Para p,q primos escolhidos, a correlação de z(pm) com z(qm) é vazia salvo p/q em [1/2,2]. Ao expandir os modos, a fase é -X_a(h/p-k/q)/(em), com m~R/p. A ressonância hq=kp para p!=q é impossível, pois p>K>=|h|>0. Para p=q só h=k ressoa. Para a energia não dilatada podemos usar p=q=1. Quando hq-kp!=0, a segunda derivada tem módulo comparável a X_a |hq-kp| p/R³. Van der Corput dá em qualquer subintervalo

    <<_Q sqrt(X_a |hq-kp|/(pR))
           + R^(3/2)/sqrt(X_a |hq-kp|p).

Como 1<=|hq-kp|<<Kp, X_a=n^(2+o(1)), R=n^(1+o(1)), K=n^o(1), o resultado é O_Q(n^(1/2+o(1))). Todas as ocorrências de n^o(1) aqui são limitadas por potências fixas de log n e log log n, uniformes em a, R, p e q; não escondem nenhuma potência de P. A multiplicação pelos pesos, usando soma parcial e a cota de amplitude acima, e a soma dos O(K²) modos preservam essa ordem. Os modos diagonais dão a energia com V_R, em vez da soma dos módulos. Conclui-se

    sum_d |z(d)|² << R V_R + O_Q(n^(1/2+o(1))),
    sum_m |z(pm)|² << (R/p) V_R + O_Q(n^(1/2+o(1))),
    |sum_m z(pm) conj(z(qm))| <<_Q n^(1/2+o(1)), p!=q.

Em toda esta faixa, R V_R >= n^(1-o(1)): R, H_a e U estão a fatores polilogarítmicos de n. A variância do número omega_P(d) dos primos escolhidos que dividem d é O(R S+P²+PS)=O(R S), como na Etapa 39. A identidade de multiplicatividade completa e duas aplicações de Cauchy-Schwarz dão

    S sum_d lambda_Q(d) z(d)
      = sum_m lambda_Q(m) sum_p lambda_Q(p) z(pm)
                 + O(R sqrt(S V_R)).

O quadrado da norma em m da soma interna sobre p é O(R S V_R + P² n^(1/2+o(1)))=O(R S V_R). O fator externo de Cauchy-Schwarz é O(sqrt R), já que m<=2R. Dividindo por S~L obtemos a cota afirmada. Não se está usando a Etapa 39 fora da faixa nela declarada; a verificação acima refaz a prova para K e X_a novos.

Para R<=H_a, a soma geométrica de R sqrt(V_R) é O(H_a(1+log(2+a))). Para R>=H_a, é a soma de sqrt(R H_a)L_R, limitada por O(sqrt(U H_a)), pois ao descer diadicamente de U o logaritmo cresce linearmente no índice, enquanto sqrt R decresce geometricamente. Também H_a(1+log(2+a))<<n/a^(3/2). Somando blocos e os finitíssimos e|Q, e incluindo o modo zero e as duas caudas, prova-se a estimativa uniforme de F_a.

Ferramentas de entrada: argumento de Kátai (Bergelson et al., DOI 10.3934/dcds.2019108, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108), e teste de segunda derivada, Graham e Kolesnik, Theorem 2.2, p. 8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf (página verificada visualmente nesta rodada). Estimativa clássica de Mertens e sua transferência para lambda_Q: Etapa 34. Não se pressupõe RH.

## 4. Cauda da inversão e soma dos erros

Seja N_T o número de inteiros da janela divisíveis por algum a² com a>T. A contagem da Etapa 35 dá

    N_T <= O(H/T+n^(2/3)).

Basta contar representações para a<=n^(2/3); para a>n^(2/3) escreva t=a²m, m=O(n^(2/3)), e há no máximo um a para cada m. A mesma cota vale para representações, mas só usaremos a de inteiros.

Para cada t, a contribuição absoluta da cauda da inversão é limitada por tau(t)^2 log b, pois há no máximo tau(t) escolhas de a, e |A(t/a²)|<=tau(t/a²)log b<=tau(t)log b. O teorema de Shiu aplicado a g(t)=tau(t)^4 dá

    sum_{X<t<b} tau(t)^4 << H (log n)^15.

Verificação das hipóteses: g multiplicativa não negativa, g(p^k)=(k+1)^4<=16^k, g(t)<<_epsilon t^epsilon, g(p)=16, e H>=X^(1/3) para n grande. A estimativa segue da forma de Shiu com módulo 1 e Mertens para primos. Fonte original: P. Shiu, A Brun–Titchmarsh theorem for multiplicative functions, J. Reine Angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161 (registro bibliográfico consultado, acesso direto ao texto original indisponível). A forma usada foi conferida também no artigo de M. Nair e G. Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (primeira página verificada visualmente nesta rodada).

Cauchy-Schwarz fornece, uniformemente em Q fixo,

    |cauda total a>T| << (log n) sqrt(N_T H (log n)^15)
                       << H (log n)^(-7/2) + n^(5/6) (log n)^(17/2).

Isto é o(H/sqrt L). Somar a estimativa de F_a da seção 3 ponderada por mu(a), somente para (a,Q)=1, é lícito: a coprimalidade de a²t com Q equivale à de ambos a,t. A primeira parcela de erro é O_Q(n/sqrt L), pois sum_{a>=1} a^-3/2 converge; a segunda é O_Q(H(1+L)/(log n)^4), pois sum a^-2 converge; a terceira é O_Q(n T/(log n)^60). Nenhuma soma infinita de erros qualitativos o(H_a) é usada.

Por fim,

    c_Q sum_{a>=1,(a,Q)=1} mu(a)/a² = 1,

por produto de Euler absolutamente convergente. A cauda do termo principal custa O(H/T). Logo C_Q^*(n)=2H+O_Q(H/sqrt L), provando a proposição.

## 5. Consequência e limite

Se a janela não contém primo, S_Q(n)=O_w(log n loglog n), como na Etapa 35: não há quadrados no interior, e para cada expoente >=3 há no máximo uma potência própria. Assim a nova condição necessária é

    E_Q^*(n)/H = 2+O_Q(1/sqrt(log log n))

em toda eventual sequência de lacunas. Uma cota limsup E_Q^*/H<2 para qualquer Q fixo seria suficiente para Legendre assintótica. Não há mais parcela R_Q a subtrair, nem constante de Brun–Titchmarsh no limiar. No entanto E_Q^* não é E_Q: é um novo coeficiente, com correções assinadas de quadrados também na paridade par. A melhora real é o cancelamento exato da parte de quadrados próprios, inclusive com Q=1, e a assíntota uniforme da soma corrigida. Não se demonstrou a desigualdade superior decisiva. Tampouco se provou que o novo resíduo seja mais simples de majorar que o anterior. Q permanece fixo; a taxa é lenta e não estabelece limiar numérico efetivo para verificar Legendre completa. A contribuição ímpar de C(t) é precisamente Lambda(t), logo a barreira de paridade não foi superada.

Próxima direção: explorar se o fator 2^omega(gcd(r,s)) permite cancelamento estrutural adicional entre compostos repetidos, ou se o custo do controle de E_Q^* continua comparável ao da soma original.

## 6. Testes executados e diagnóstico

Arquivo square_inversion_test.py (biblioteca padrão Python). Comandos realmente executados no ambiente local em 10/12/2026:

    python square_inversion_test.py --test
    python square_inversion_test.py
    git hash-object square_inversion_test.py

4/4 testes aprovados em 0.300 s. A identidade da inversão, a projeção de paridade e a igualdade para livres de quadrados foram testadas nos inteiros 2..10000 com pesos aditivos inteiros em vez de logs, corte geométrico exato; verificamos também o corte reescalado para n<75, a reciprocidade local elementar de Euler em frações e a contagem de cauda em exemplos finitos. O teste de Euler é somente a identidade algébrica local, não testa convergência. Hash Git dos bytes efetivamente executados: 2009fe4fc841e60be5e16044cf7b0b0bfeedfeb2.

Cinco janelas segmentadas, n=128,512,2048,8192,32768, para Q=1 e 210. Último extremo 32769²=1073807361. Não se fez crivo integral até esse extremo. Os logaritmos e pesos do relatório são ponto flutuante, não certificação da assíntota. A tabela compara as somas normalizadas por H.

| n | Q | A_Q/H | C_Q^*/H | E_Q^*/H | S_Q/H | (E_Q^*-E_Q)/H |
|---:|---:|---:|---:|---:|---:|---:|
|128|1|3.046041604|1.912840500|0.999006770|0.913833730|-0.470703601|
|128|210|1.721368863|1.699462241|0.785628510|0.913833730|0.000000000|
|512|1|3.167475616|1.970038389|0.990051974|0.979986415|-0.505657147|
|512|210|1.860874819|1.826242696|0.846256281|0.979986415|-0.016594318|
|2048|1|3.228443853|1.977599047|0.990023569|0.987575479|-0.608842631|
|2048|210|2.005638314|1.957471452|0.969895973|0.987575479|-0.020820273|
|8192|1|3.259011691|1.993162730|1.051094702|0.942068028|-0.623452717|
|8192|210|2.030649497|1.976985413|1.034917386|0.942068028|-0.025847718|
|32768|1|3.274771493|1.996349943|1.005763227|0.990586717|-0.630560004|
|32768|210|2.043806884|1.984065475|0.993478758|0.990586717|-0.024249586|

O total corrigido aproxima-se de 2 nas amostras de ambos os Q; a diferença na parcela par ilustra que não se trata de simplesmente elevar o limiar do antigo resíduo. Nenhuma amostra controla outras janelas nem certifica a prova assintótica.

Sem merge, PR, build remoto ou gasto externo iniciado. Main e prova upstream preservadas. Lean, revisão independente e originalidade pendentes. Legendre permanece em aberto.
