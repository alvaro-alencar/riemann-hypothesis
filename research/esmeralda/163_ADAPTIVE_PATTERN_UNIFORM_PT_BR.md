# Etapa 163 — Norma por padrões exatos com corte adaptativo e taxa uniforme

15/12/2026. HEAD inicial 160ea0eeb1f3b6f37344b12c6b2434f5c873a798 (162); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 106, 107, 145, 146, 156 e 162. Sem reivindicação de prioridade. Dedução que herda a discrepância assinada interna 105–106, ainda sem revisão independente; não assume RH.

## 1. Enunciado

H=2n+1, L=log n, W e A(t) da 35. Fixe K>=1. Para cada segundo menor primo q escolha um corte Y_q (pode depender de n) com q<=Y_q<=q^K. Para t livre de quadrados com pelo menos dois primos, d(t) é o produto de TODOS os primos de t <=Y_q. Seja M_d a soma W(t)A(t) sobre os t da janela com esse padrão, lambda(t)=1 e (t,Q)=1, Q primorial arbitrário. O padrão d determina seus dois menores primos p<q e portanto o corte que o define. Para cada escolha de cortes a norma N(Z)=sum_{d:q<=Z}|M_d| é definida uma vez; não permite escolher t individualmente.

Existem c0,a,C>0 dependentes de K tais que, uniformemente em 3<=Z<=n^c0, Q e nas escolhas de Y_q, para qualquer A0>0 fixo,

    N(Z)/H <= C exp(-a v log v) + O_{K,A0}(L^(-A0)),     v=L/log Z.       (1)

Em particular Z=exp(L/log L) dá N(Z)/H=O_{K,A0}(L^-A0) para todo A0, pois v=log L. Para Z=n^c, c<=c0 fixo, limsup <= C exp(-a c^-1 log(1/c)). Para Z=n^o(1), dá o(H) na mesma norma. Caso K=1, recupera e fortalece quantitativamente a norma por pares da 107, cuja cota era C exp(-b/c). K=2 permite preservar TODOS os fatores até q² em cada padrão, sem restrição final de produto. Não afirmamos controle de padrões até um corte fixo n^c para q muito menor que n^(c/K): são normas diferentes. O resultado da 162 para faixa externa polinomial está contido quando seu corte satisfaz q<=Y<=q^K.

## 2. Padrões com produto pequeno

Fixe alpha=delta=eta=10^-4, c0<=min(eta/(8K),alpha/(4K)), e reduza c0 em função de K nas estimativas seguintes. Para d<=n^alpha, d=pqm, t=dUV, use o projetor da 162:

    B_d(t)=sum_{c|m} sum_{UV=t/d} lambda(c)lambda(U)
                 tau(log(c² U/(m V))),
    tau(x)=max(0,min(2log p,log(pq)-|x|)).

Por agrupamento de quartetos é A(t) para lambda(t)=1; para lambda(t)=-1, a troca c->m/c e U<->V mantém tau e inverte o sinal. Aqui e adiante a letra c do divisor não é o expoente do corte Z=n^c. A coprimalidade com Q primorial equivale a p>z (z seu último primo), de modo que só seleciona padrões. Como q e Y_q são determinados por d, não há multiplicidade extra de cortes.

Camada 0<=s<2log p: U está entre sqrt(t) exp(s/2)/(pq c) e sqrt(t) exp(-s/2)/c, com comprimento logarítmico log(pq)-s. Congelar sqrt(t) em n altera cada extremo em <=1, e cada U nessa faixa tem O(1) parceiros V (d U>=n-O(d)). Para l1|U,l2|V, h comprimento do supernível de W, invocamos a contagem assinada 106 §2 e 162 §3, com lambda(U) e divisibilidades l_i<=n^(2delta+eta); d l_i<=n^.0004. Principal assinado lambda(l1) h/(d l1 l2) vezes soma lambda(j)/j na banda U/l1, que é O_B(L^-B) para todo B pelo TNP clássico e Abel (argumentos >=n^.9995). Resto uniforme O(n^(.99+o(1))). Sem sinal, principal h(log(pq)-s)/(d l1 l2). Não damos nova prova do lema recíproco.

Use a expansão quadrática de 106 truncada a<=n^delta, P^-(a)>Y_q, antes de aproximar a rugosidade de UV. Para a>n^delta conte a²|t por H/a²+1 até n^(2/3) e acima fixe t/a², como 35. A multiplicidade de todos os (d,c,U,V) por t é n^o(1), mesmo antes de agrupar por padrão, e W e log p são n^o(1). Logo o custo total é O(n^(1-delta+o(1))+n^(2/3+o(1))), não multiplicado pelo número de padrões.

Para cada q aplique Bonferroni graduado de 107/162 aos blocos (Y_q^(2^(-j-1)),Y_q^(2^(-j))], com k0=2 floor(eta L/(8 log Y_q)), k_j=k0+2j, P_j=sum_{i<=k_j}(-1)^i binom(r_j,i), P=prod P_j, I=1_{P^-(UV)>Y_q}, B=sum_j binom(r_j,k_j)prod_{i!=j}P_i. Temos 0<=P-I<=B. Suporte e<=n^eta por (2k0+4)log Y_q<=eta L, inclusive último bloco pequeno. Em cada bloco o modelo ALGÉBRICO dos principais g(r)=2/r-1/r² tem M_j=sum g(r)<=M e V_j=prod(1-g(r))>=v_*>0 absolutos por Mertens. Assim T_j/V_j<=M^k_j/(v_* k_j!)<=exp(-k_j log k_j/2) para k0 suficientemente grande. Somando os termos B com os produtos de (1+T_i/V_i) limitados, segue

    E B << V(Y_q) exp(-k0 log k0/2),
    V(Y_q)=prod_{r<=Y_q}(1-1/r)^2 << (log Y_q)^-2.

Como k0>=eta (L/log q)/(4K)-2, para v_q=L/log q>=1/c0 a última exponencial é <=exp(-a1 v_q log v_q) com a1>0 dependente de K. Essa retenção do fatorial é importante; não o substituímos pela exponencial simples da 107. Não se postula independência de fatores físicos.

A expansão de a usa cinco parcelas por primo, a de e três, com suportes disjuntos; as densidades absolutas de a são prod(3/r²+2/r³) somáveis. No erro positivo preservamos os sinais internos dos indicadores (densidade prod(3/r²-2/r³)); majoramos |P-I| vezes a soma ABSOLUTA dos indicadores a²|UV, nunca substituímos diretamente um indicador numa soma assinada por uma majorante. Divisibilidades cabem em l_i<=a² e<=n^.0003. Somar erros por (d,c) e (a,e) custa n^(alpha+delta+eta+o(1)), pois d<=n^alpha e as escolhas de c são <=tau_div(d); há O(log log n) blocos e integração de camadas e W custa apenas n^o(1). Logo resto total O(n^(.9903+o(1))) e cauda quadrática têm economia de potência. O principal assinado do polinômio P, somado em módulo por padrão, é O_B(H L^-B) para todo B (reindexando B na entrada de Möbius), pois a soma absoluta ponderada de e custa O(log²(2Y_q)), a de a O(1), e sum_{d<=n^alpha}tau_div(d)/d=O(L²).

Após integração de s e W, o principal positivo de erro do crivo é limitado, em unidades H, por

    C sum_{q<=Z} exp(-a1 v_q log v_q) / (log Y_q)^2
        * sum_{p<q} (log p log q)/(pq)
        * prod_{q<r<=Y_q}(1+2/r).

O fator 2 por escolha c|m foi incorporado ao produto e a extensão d sem limite no majorante positivo é legítima. Mertens dá prod<<_K 1, sum_{p<q}log p/p<<log q. Como log Y_q>=log q, resulta C_K sum_{q<=Z} exp(-a1 v_q log v_q)/q. Isso remove a perda log log n que apareceria se usássemos apenas o pior erro de crivo para todos os q.

## 3. Cauda de produto grande

Se d>n^alpha, pq<=Y_q²<=n^alpha/Y_q pela escolha de c0. Comece com f=pq e multiplique primos de d acima de q até ultrapassar n^alpha/Y_q. Assim n^alpha/Y_q<f<=n^alpha, f=pqb, b sf com primos em (q,Y_q], f|d. Conte todas as testemunhas, em majorante positivo. Como t=fv' sf, 2^omega(t)=2^omega(f)2^omega(v'), P^-(v')>q. O majorante da 162 |A(t)|<=2^(omega(t)-1)log p e Shiu para g(v')=2^omega(v')1_{P^-(v')>q}, x=n²/f, y=H/f>=x^(1/3) dão

    sum_{x<v'<=x+y}g(v') << H/(f L) (L/log q)^2.

A constante de Shiu é uniforme em q: g(r^j)<=2^j, g(v')<=tau_div(v')<<_eps v'^eps. Portanto a massa normalizada (inclusive soma de módulos por padrão) é no máximo

    C sum_{q<=Z} sum_{p<q} log p/(pq) * L/(log q)^2
        * sum_{b sf, primes in (q,Y_q], pq b>n^alpha/Y_q} 2^omega(b)/b.

Ponha u=alpha L/log Y_q, v0=(log u)/2, sigma=v0/log Y_q. Rankin e pq<=Y_q² dão

    sum_b 2^omega(b)/b <= exp(-(u-3)v0) prod_{q<r<=Y_q}(1+2r^sigma/r)
                        <= exp(-(u-3)v0+C_K sqrt(u)).

A última desigualdade usa r^sigma<=sqrt u e sum_{q<r<=q^K}1/r=O_K(1), uniforme até q pequeno. Como alpha v_q/K<=u<=alpha v_q, para c0 suficientemente pequeno a exponencial é <=exp(-a2 v_q log v_q) uniformemente, inclusive q fixo. A soma em p custa O(log q), deixando C sum_{q<=Z} v_q exp(-a2 v_q log v_q)/q. Absorva v_q na exponencial reduzindo a2. A cauda não pressupõe independência nem relaxa a rugosidade do cofator antes de aplicar Shiu.

## 4. Soma uniforme das escalas

Nas duas parcelas anteriores, particione q por (log Z)/2^(j+1)<log q<=(log Z)/2^j. A massa de 1/q em cada bloco é O(1) por Mertens, inclusive último bloco pequeno. Temos v_q>=2^j v. Para v>=1/c0>2,

    sum_j exp(-a' 2^j v log(2^j v))
       <= sum_j exp(-a' (j+1) v log v)
       <= C exp(-a' v log v).

Conclui (1), sem trocar limites nem presumir que a estimativa de 162 para beta fixo seja uniforme em beta. A prova dá taxa quantitativa para cortes móveis e admite máscaras dependentes de d (não de t dentro da classe). Não há necessidade de obter a norma absoluta da série contínua 158. Este resultado ainda só cobre segundos primos de expoente muito pequeno; não resolve a região central/grande nem a massa positiva dos semiprimos.

## 5. Evidência reproduzível e fontes

Código adaptive_outer_pattern_163.js, commit 7e344d2c3a8471d907cb98b75420efd22e0f5d3d, blob 03399e44e6a1ae32aced653fe5dfb5c84d07f77d. Corpo run executado duas vezes em V8, resultados idênticos:
{"windows":127,"projectors":27522,"odd":11384,"patterns":21956,"witnesses":95758,"blockBudgets":42,"bonfMasks":8788}
127 janelas n=20,23,...,398, com Y_q=q². Crivo SPF, pesos aditivos inteiros p em vez de log p, numerador inteiro do kernel W, comparação independente da soma centrada e do projetor (incluindo a anulação ímpar). A contagem de padrões inclui repetições entre janelas. Testemunhas em subconjuntos sintéticos dos primeiros até 12 primos em (q,q²], R=q^4, orçamento por blocos com potências inteiras e desigualdades pontuais de Bonferroni com BigInt. São testes algébricos, não avaliação assintótica, nem certificação de Shiu, discrepância assinada ou Lean.

Fontes primárias consultadas: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (formulação de Shiu e uniformidade, página visualizada); Shiu, J. Reine Angew. Math. 313 (1980), 161–170, https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/ (registro original); Rosser–Schoenfeld (1962), p.68 eqs.2.30–2.32, https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf (página visualizada). Green–Tao (2008), p.1864, eq.1.1, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf (texto consultado). Não atribuímos a esses autores o novo enunciado nem validamos automaticamente a estimativa interna 106.

## 6. Limites e decisão

Ganho: nova norma adaptativa uniforme, com erro de toda ordem logarítmica até exp(L/log L), e cota melhor que a exponencial simples da 107 quando K=1. Nenhuma melhora da cota global E_Q/H<2 ou dos quadrados próprios R_Q (a cota 146 fica intacta), nenhuma certificação Lean, revisão independente ou limiar numérico. A entrada analítica 105–106 é uma dependência interna importante. Não demonstramos Legendre nem RH. Priorizar agora as classes de segundos primos maiores, em vez de multiplicar refinamentos no setor pequeno. Nenhum force, merge, PR upstream, build remoto solicitado ou gasto externo.
