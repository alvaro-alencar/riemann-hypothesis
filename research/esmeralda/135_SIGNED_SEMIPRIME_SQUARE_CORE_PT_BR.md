# Etapa 135 — Correção unilateral semiprima e obstrução com três fatores

14/12/2026. HEAD inicial 0add324a11480cd5467fa11547c66bc420e36a02 (134), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 132–134. Decisão: preservar o sinal físico da correção, em vez de gastar a cota absoluta da 134 na direção superior. Não é cota da massa semiprima total, nem de R_Q.

## 1. Resultado (sem RH, reutilizando a entrada aritmética da 134)

Notação da 134: L=log n, H=2n+1, W(t)=30v²(1-v)², v=(t-n²)/H na janela aberta; t=a²pq, p<q primos distintos, A(s)=sum_{d|s,d<sqrt(s)} lambda(d) log(s/d²), m=m(a,pq) da 133. Defina Delta=A(t)-m A(pq), Delta_+=max(Delta,0). Se Q_z é o primorial até z>=2, então

    U_2(Q_z;n)=H^-1 sum_{t=a²pq,(t,Q_z)=1} W(t) Delta_+
       << 1/(L² z³ log z)+n^(-1/4000).                         (1)

Para z~D log n, D>0 fixo, isto é O_D(1/(log^5 n loglog n)). A 134 controlava a norma absoluta por O_D(loglog n/log³ n); não há contradição, pois os erros negativos dominantes não custam na majorante superior. (1) vale para qualquer subconjunto da janela, e majoriza também a soma assinada, não seu módulo. Para Q=1 não há aqui melhora de ordem logarítmica sobre a 134.

## 2. Sinal elementar exato

Suponha gcd(a,pq)=1, pq>=a². Escreva x=log(q/p)>=0 e T_x(y)=(y-x)_+ para y>=0. Da 133(6)/134(4) generalizada, Delta=-sum_s c_s T_x(|s|). O polinômio residual de a é a convolução dos fatores sum_{k=0}^{2h}(-1)^k delta_{(2h-2k)log r} para r^h||a. O suporte está em [-2log a,2log a]. Rechecagem: os divisores 1,pq não contribuem pois log(pq)>=2log a; os divisores p,q têm lambda=-1 e argumentos ±x, cancelando o fator 1/2 da identidade física. Logo o sinal tem o menos indicado.

* a=r^h: ponha u=2log r. A soma S=-Delta é 2 sum_{j=1}^h (-1)^(h-j) T_x(ju). Agrupando os termos consecutivos de cima para baixo, cada diferença T_x(ju)-T_x((j-1)u) é não negativa; se sobrar T_x(u), também não negativa. Assim Delta<=0 para TODA potência prima.
* a=rs, r,s distintos: ponha u=2log r, v=2log s. Convolva (delta_{-u}-delta_0+delta_u) com o fator v. Então S=2[T_x(u+v)+T_x(|u-v|)-T_x(u)-T_x(v)]. Para x>=0, T_x(u+v)>=T_x(u)+T_x(v): se ambos u,v>=x o excesso é x; se só um>=x, o excesso é o outro; se nenhum>=x, é trivial. Logo S>=0 e Delta<=0.

Portanto para Omega(a)<=2 (com multiplicidades), a correção é não positiva nas condições dadas. a=1 é igualdade. Não supomos sinal para a arbitrário.

## 3. Incidências e terceiro momento de raridade

Para a<=n^.001, pq>=a² na janela, para n grande. Se q>=a²p, Delta=0 pela localização 134, inclusive quando a e pq se sobrepõem. Se q<a²p, segue p>n/a²>a e também q>a. Logo gcd(a,pq)=1 automaticamente nos únicos casos relevantes. Assim Delta_+ só pode vir de Omega(a)>=3, e de potências não puras.

A prova da 134(1), antes de somar em a, majoriza a contribuição absoluta de cada a pequeno por C D(a)(log a)²/(a² L²), mais erros cuja soma é O(n^(-1/4000)), onde D(a)=tau(a²). Para a grande a>n^.001, a cauda de contagem da 134 fornece a mesma economia em potência de n. Aplicar esse argumento somente a Omega(a)>=3 dá

    U_2(Q_z;n) << L^-2 sum_{(a,Q_z)=1,Omega(a)>=3} D(a)(log a)²/a²
                     + n^(-1/4000).                            (2)

Não alteramos o crivo nem sua faixa de uniformidade. A entrada é a cota recíproca 110/134(5) (Granville–Ramaré, Erdős–Turán e Selberg); não a substituímos por uma assíntota de pares primos.

Para majorar a série em (2), sobreconte a= b r s w por todos os trios ordenados de primos r,s,w>z, permitindo repetições. Todo a de Omega>=3 é coberto. D é submultiplicativa: 2(i+j)+1<=(2i+1)(2j+1), logo D(a)<=27D(b). Também (log a)²<=4[(log b)²+(log r)²+(log s)²+(log w)²]. Escreva B_j=sum_b D(b)(log b)^j/b² (j=0,2, finitos), S_j=sum_{p>z}(log p)^j/p². Relaxar (b,Q_z)=1 só aumenta a majorante. Segue

    serie <=108[B_2 S_0³+3 B_0 S_0² S_2].

Por Chebyshev e soma parcial (ou TNP de Selberg), S_0<<1/(z log z), S_2<<log z/z. Então a expressão é O(1/(z³ log z)), provando (1). Os erros são uniformes em z inclusive móvel; se z for pequeno a estimativa não implica uma nova ordem em n. Nenhum RH, apenas entradas incondicionais anteriores que não tiveram revisão independente.

## 4. Contramodelo aritmético a sinal universal

O sinal não se estende a todos os a. Teste exato: a=11*13*17=2431, p=2503, q=400481 (primalidade por divisão de teste). Temos pq>=a² e coprimalidade. Enumeração de divisores e fórmula física, independentemente, dão

    exp(Delta)=376615688645838148373891761 / 273800835761405882922721 > 1.

Portanto Delta>0. Isso refuta a extensão ingênua de Delta<=0 a Omega(a)=3. Não é um contramodelo a Legendre ou a (1), nem mostra otimalidade assintótica da cota superior (1).

## 5. Código, fontes, limites

Código semiprime_signed_square_core_test.js: corpo executado em V8 duas vezes antes da criação da árvore; as razões exp(A), exp(Delta) e a predição via polinômio residual são comparadas exatamente em BigInt, sem tolerância. Os testes de primalidade usam divisão de teste para inteiros pequenos. Saída:
```json
{
  "checks": 49099,
  "zero": 3261,
  "negative": 45838,
  "witness": {
    "a": 2431,
    "p": 2503,
    "q": 400481,
    "ratioNumerator": "376615688645838148373891761",
    "ratioDenominator": "273800835761405882922721"
  }
}
```
Os 49.099 casos com Omega(a)<=2 e pq>=a², coprimos, têm 3.261 zeros e 45.838 negativos. A testemunha positiva de Omega=3 foi encontrada por busca. Não se testaram constantes do crivo ou assíntotas; os sinais gerais seguem da demonstração, não da amostra.

Fontes primárias conferidas visualmente: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teorema 9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf (entrada da 134); Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305, (1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf (somas primas). A dedução do sinal e a sobrecontagem de trios são elementares; não reivindicamos novidade na literatura.

Limites: a economia é apenas na correção superior do núcleo semiprimo, não em sua massa total nem nos setores superiores. Não há nova cota de R_Q, E_Q/H<2, certificação Lean ou revisão independente. Legendre e RH abertas. Não se solicitou force, merge, PR upstream, build remoto ou serviço pago.
